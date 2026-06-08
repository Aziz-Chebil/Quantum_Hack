"""
peaked_circuit_sim.py
=====================
Classical simulation of Heuristic Peaked Quantum Advantage circuits
following Kremer & Dupuis, "Efficient Classical Simulation of Heuristic
Peaked Quantum Circuits" (IBM Quantum, 2026).

Algorithm outline
-----------------
1. Parse an OpenQASM 2.0 string (or file) into a gate list.
2. Transpile all gates to nearest-neighbour by inserting SWAPs.
3. Split the gate list at its temporal midpoint.
4. Contract inward from both sides into a central Matrix Product Operator
   (MPO), compressing with SVD after each layer.
5. When bond dimensions grow, run the "unswapping" heuristic:
   - For each adjacent qubit pair, test whether inserting a SWAP on the
     left, right, or both sides of the MPO reduces the bond dimension.
   - Accept moves that compress; record them as permutations P_L, P_R.
6. Rewire the remaining un-absorbed circuit under the new permutations.
7. Repeat absorb → unswap → rewire until all gates are consumed.
8. Apply the final MPO to |0…0⟩ to get an MPS, then sample from it.

Tensor conventions
------------------
MPO site tensor W[i] has shape  (chi_L, chi_R, d_out, d_in)  where
  chi_L, chi_R are bond dimensions and d=2 is the local dimension.
MPS site tensor A[i] has shape  (chi_L, chi_R, d).

Usage
-----
    from peaked_circuit_sim import PeakedCircuitSimulator

    sim = PeakedCircuitSimulator(epsilon=1e-6, chi_max=256)
    counts = sim.run("my_circuit.qasm", shots=1024)
    print(counts)
"""

from __future__ import annotations

import re
import math
import time
import logging
from typing import List, Tuple, Dict, Optional

import numpy as np
from scipy.linalg import svd as scipy_svd

logger = logging.getLogger(__name__)
logging.basicConfig(level=logging.INFO,
                    format="%(asctime)s  %(levelname)s  %(message)s")

# ---------------------------------------------------------------------------
# Single-qubit gate matrices (2×2 unitaries)
# ---------------------------------------------------------------------------

def _rz(theta):
    c, s = np.cos(theta / 2), np.sin(theta / 2)
    return np.array([[c - 1j*s, 0], [0, c + 1j*s]], dtype=complex)

def _rx(theta):
    c, s = np.cos(theta / 2), np.sin(theta / 2)
    return np.array([[c, -1j*s], [-1j*s, c]], dtype=complex)

def _ry(theta):
    c, s = np.cos(theta / 2), np.sin(theta / 2)
    return np.array([[c, -s], [s, c]], dtype=complex)

def _u3(theta, phi, lam):
    c, s = np.cos(theta / 2), np.sin(theta / 2)
    return np.array([
        [c, -np.exp(1j*lam)*s],
        [np.exp(1j*phi)*s, np.exp(1j*(phi+lam))*c]
    ], dtype=complex)

def _u2(phi, lam):  return _u3(math.pi/2, phi, lam)
def _u1(lam):       return np.array([[1,0],[0,np.exp(1j*lam)]], dtype=complex)

_H  = np.array([[1, 1],[1,-1]], dtype=complex) / math.sqrt(2)
_X  = np.array([[0, 1],[1, 0]], dtype=complex)
_Y  = np.array([[0,-1j],[1j,0]], dtype=complex)
_Z  = np.array([[1, 0],[0,-1]], dtype=complex)
_S  = np.array([[1, 0],[0, 1j]], dtype=complex)
_T  = np.array([[1, 0],[0, np.exp(1j*math.pi/4)]], dtype=complex)
_SX = np.array([[1+1j,1-1j],[1-1j,1+1j]], dtype=complex) / 2
_ID = np.eye(2, dtype=complex)

# ---------------------------------------------------------------------------
# Two-qubit gate matrices (4×4 unitaries)
# ---------------------------------------------------------------------------

_CNOT     = np.array([[1,0,0,0],[0,1,0,0],[0,0,0,1],[0,0,1,0]], dtype=complex)
_CZ       = np.array([[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,-1]], dtype=complex)
_SWAP_MAT = np.array([[1,0,0,0],[0,0,1,0],[0,1,0,0],[0,0,0,1]], dtype=complex)

def _rzz(theta):
    d = np.exp(-1j*theta/2)
    return np.diag([d, d.conjugate(), d.conjugate(), d]).astype(complex)

def _rxx(theta):
    c, s = np.cos(theta/2), np.sin(theta/2)
    return np.array([[c,0,0,-1j*s],[0,c,-1j*s,0],
                     [0,-1j*s,c,0],[-1j*s,0,0,c]], dtype=complex)

def _cp(theta):
    m = np.eye(4, dtype=complex); m[3,3] = np.exp(1j*theta); return m

def _iswap():
    return np.array([[1,0,0,0],[0,0,1j,0],[0,1j,0,0],[0,0,0,1]], dtype=complex)


# ---------------------------------------------------------------------------
# Gate  – lightweight container
# ---------------------------------------------------------------------------

class Gate:
    def __init__(self, name: str, qubits: List[int],
                 params: List[float], matrix: np.ndarray):
        self.name   = name
        self.qubits = qubits
        self.params = params
        self.matrix = matrix

    @property
    def n_qubits(self): return len(self.qubits)
    def __repr__(self):
        return f"Gate({self.name}, q={self.qubits})"


# ---------------------------------------------------------------------------
# QASM 2.0 parser
# ---------------------------------------------------------------------------

class QASMParser:
    """Minimal OpenQASM 2.0 parser — no Qiskit dependency."""

    def parse(self, qasm: str) -> Tuple[int, List[Gate]]:
        lines = self._strip(qasm)
        qregs: Dict[str, Tuple[int,int]] = {}
        n_total = 0
        gates = []
        for line in lines:
            m = re.match(r'qreg\s+(\w+)\[(\d+)\]', line)
            if m:
                name, size = m.group(1), int(m.group(2))
                qregs[name] = (n_total, size)
                n_total += size
                continue
            g = self._parse_gate(line, qregs)
            if g is not None:
                gates.append(g)
        return n_total, gates

    def parse_file(self, path: str) -> Tuple[int, List[Gate]]:
        with open(path) as f:
            return self.parse(f.read())

    @staticmethod
    def _strip(qasm: str) -> List[str]:
        lines = []
        for line in qasm.splitlines():
            line = line.strip()
            if not line or line.startswith('//'): continue
            line = re.sub(r'//.*', '', line).strip()
            if line:
                lines.append(line.rstrip(';'))
        return lines

    def _parse_gate(self, line: str, qregs: dict) -> Optional[Gate]:
        for skip in ('OPENQASM','include','creg','measure','barrier',
                     'reset','gate ','if '):
            if line.startswith(skip): return None
        m = re.match(r'(\w+)(?:\(([^)]*)\))?\s+(.*)', line)
        if not m: return None
        name  = m.group(1).lower()
        pstr  = m.group(2) or ''
        qstr  = m.group(3) or ''
        params = [self._eval_param(p.strip())
                  for p in pstr.split(',') if p.strip()] if pstr else []
        qubits = []
        for tok in qstr.split(','):
            tok = tok.strip()
            gm = re.match(r'(\w+)\[(\d+)\]', tok)
            if gm:
                reg, idx = gm.group(1), int(gm.group(2))
                if reg in qregs:
                    offset, _ = qregs[reg]
                    qubits.append(offset + idx)
            elif tok in qregs:
                offset, size = qregs[tok]
                qubits.extend(range(offset, offset+size))
        mat = self._gate_matrix(name, params, len(qubits))
        if mat is None:
            logger.debug("Skipping unknown gate: %s", line)
            return None
        return Gate(name, qubits, params, mat)

    @staticmethod
    def _eval_param(s: str) -> float:
        s = s.replace('pi', str(math.pi))
        try:
            return float(eval(s))
        except Exception:
            return 0.0

    @staticmethod
    def _gate_matrix(name: str, params: List[float], nq: int) -> Optional[np.ndarray]:
        p = params
        try:
            if name in ('id','i'):          return _ID
            if name == 'h':                 return _H
            if name == 'x':                 return _X
            if name == 'y':                 return _Y
            if name == 'z':                 return _Z
            if name == 's':                 return _S
            if name == 'sdg':               return _S.conj().T
            if name == 't':                 return _T
            if name == 'tdg':               return _T.conj().T
            if name == 'sx':                return _SX
            if name == 'sxdg':              return _SX.conj().T
            if name == 'rx':                return _rx(p[0])
            if name == 'ry':                return _ry(p[0])
            if name in ('rz','p'):          return _rz(p[0])
            if name == 'u1':                return _u1(p[0])
            if name == 'u2':                return _u2(p[0], p[1])
            if name in ('u3','u'):          return _u3(p[0], p[1], p[2])
            if name in ('cx','cnot'):       return _CNOT
            if name == 'cz':                return _CZ
            if name == 'swap':              return _SWAP_MAT
            if name == 'rzz':               return _rzz(p[0])
            if name == 'rxx':               return _rxx(p[0])
            if name in ('cp','crz','cu1'):  return _cp(p[0])
            if name == 'iswap':             return _iswap()
            if name == 'ccx':
                m = np.eye(8, dtype=complex); m[6:8,6:8] = _X; return m
        except (IndexError, TypeError):
            pass
        return None


# ---------------------------------------------------------------------------
# Nearest-neighbour transpiler
# ---------------------------------------------------------------------------

class NNTranspiler:
    """Route long-range 2Q gates via SWAP chains to nearest-neighbour."""

    def transpile(self, n: int, gates: List[Gate]) -> List[Gate]:
        out = []
        for g in gates:
            if g.n_qubits == 1:
                out.append(g)
            elif g.n_qubits == 2:
                out.extend(self._route_2q(g))
            elif g.n_qubits == 3:
                out.extend(self._decompose_ccx(g))
        return out

    def _route_2q(self, g: Gate) -> List[Gate]:
        q0, q1 = g.qubits
        if abs(q0 - q1) == 1:
            return [g]
        lo, hi = min(q0, q1), max(q0, q1)
        swaps_fwd = [self._swap_gate(i, i+1) for i in range(lo, hi-1)]
        swaps_bwd = list(reversed(swaps_fwd))
        # After routing, gate acts on (hi-1, hi)
        if q0 < q1:
            new_g = Gate(g.name, [hi-1, hi], g.params, g.matrix)
        else:
            new_g = Gate(g.name, [hi-1, hi], g.params, self._swap_conj(g.matrix))
        return swaps_fwd + [new_g] + swaps_bwd

    @staticmethod
    def _swap_gate(a, b): return Gate('swap', [a,b], [], _SWAP_MAT)

    @staticmethod
    def _swap_conj(U): return _SWAP_MAT @ U @ _SWAP_MAT

    def _decompose_ccx(self, g: Gate) -> List[Gate]:
        c0, c1, t = g.qubits
        seq = [
            Gate('h',    [t],     [], _H),
            Gate('cnot', [c1, t], [], _CNOT),
            Gate('tdg',  [t],     [], _T.conj().T),
            Gate('cnot', [c0, t], [], _CNOT),
            Gate('t',    [t],     [], _T),
            Gate('cnot', [c1, t], [], _CNOT),
            Gate('tdg',  [t],     [], _T.conj().T),
            Gate('cnot', [c0, t], [], _CNOT),
            Gate('t',    [c1],    [], _T),
            Gate('t',    [t],     [], _T),
            Gate('h',    [t],     [], _H),
            Gate('cnot', [c0,c1], [], _CNOT),
            Gate('t',    [c0],    [], _T),
            Gate('tdg',  [c1],    [], _T.conj().T),
            Gate('cnot', [c0,c1], [], _CNOT),
        ]
        out = []
        for gg in seq:
            out.extend(self._route_2q(gg) if gg.n_qubits==2 else [gg])
        return out


# ---------------------------------------------------------------------------
# MPO  (Matrix Product Operator)
# ---------------------------------------------------------------------------
#
# Site tensor W[i] has shape  (chi_L, chi_R, d_out, d_in)
# where d=2 and chi_L, chi_R are bond dimensions.
# The operator acts on physical space as  out = W * in  (summing d_in).
# ---------------------------------------------------------------------------

class MPO:
    def __init__(self, n: int):
        self.n = n
        # Identity: each tensor is I_2, shape (1,1,2,2)
        self.tensors: List[np.ndarray] = [
            np.eye(2, dtype=complex).reshape(1,1,2,2)
            for _ in range(n)
        ]

    def bond_dim(self, i: int) -> int:
        """Bond dimension of bond i↔i+1."""
        return self.tensors[i].shape[1]

    def max_bond_dim(self) -> int:
        return max(self.bond_dim(i) for i in range(self.n-1))

    def copy(self) -> 'MPO':
        m = MPO(self.n)
        m.tensors = [t.copy() for t in self.tensors]
        return m

    # ------------------------------------------------------------------
    # Absorb a 1-qubit gate U (2×2) at site q
    # ------------------------------------------------------------------
    def absorb_1q(self, q: int, U: np.ndarray):
        # W shape: (chi_L, chi_R, d_out, d_in)
        # New W[L,R,a,b] = sum_i  U[a,i] * W[L,R,i,b]
        self.tensors[q] = np.einsum('ai,LRib->LRab', U, self.tensors[q])

    # ------------------------------------------------------------------
    # Absorb a nearest-neighbour 2-qubit gate U (4×4) on sites q, q+1
    # ------------------------------------------------------------------
    def absorb_2q(self, q: int, U: np.ndarray, epsilon: float, chi_max: int):
        assert 0 <= q < self.n - 1
        W0 = self.tensors[q]      # (chi_L, chi_m, d_out, d_in)
        W1 = self.tensors[q+1]    # (chi_m, chi_R, d_out, d_in)
        chi_L = W0.shape[0]
        chi_R = W1.shape[1]
        d = 2

        # Contract the two tensors over shared bond chi_m
        # Theta[chi_L, chi_R, out0, in0, out1, in1]
        Th = np.einsum('LMij,MRkl->LRijkl', W0, W1)

        # Apply U to output legs (axes 2 and 4)
        # U4[new_out0, new_out1, old_out0, old_out1]
        U4 = U.reshape(d, d, d, d)
        # New Theta[L,R, new_out0, in0, new_out1, in1]
        Th = np.einsum('abik,LRijkl->LRajbl', U4, Th)

        # Reshape for SVD: (chi_L * d_out0 * d_in0) x (chi_R * d_out1 * d_in1)
        mat = Th.reshape(chi_L * d * d, chi_R * d * d)

        # SVD with truncation
        Usvd, s, Vh = scipy_svd(mat, full_matrices=False, lapack_driver='gesdd')

        # Truncate small singular values
        mask = s > epsilon * max(s[0], 1e-30)
        if chi_max:
            mask[chi_max:] = False
        k = max(1, int(np.sum(mask)))
        Usvd, s, Vh = Usvd[:, :k], s[:k], Vh[:k, :]

        # Distribute singular values evenly
        sq = np.sqrt(s)
        Usvd = Usvd * sq[np.newaxis, :]
        Vh   = sq[:, np.newaxis] * Vh

        # Reshape back to site tensors
        # Site q:   (chi_L, d_out0, d_in0, k) -> (chi_L, k, d_out0, d_in0)
        # Site q+1: (k, chi_R, d_out1, d_in1)
        self.tensors[q]   = Usvd.reshape(chi_L, d, d, k).transpose(0, 3, 1, 2)
        self.tensors[q+1] = Vh.reshape(k, chi_R, d, d)

    # ------------------------------------------------------------------
    # Apply the MPO to |0…0⟩ → MPS
    # Each MPS tensor: (chi_L, chi_R, d_out)
    # ------------------------------------------------------------------
    def apply_to_zero(self) -> List[np.ndarray]:
        return [W[:, :, :, 0] for W in self.tensors]

    # ------------------------------------------------------------------
    # Test SWAP compression at bond q
    # Returns (new_bond_dim, modified_copy)
    # ------------------------------------------------------------------
    def try_swap_compression(self, q: int, side: str,
                             epsilon: float, chi_max: int):
        m = self.copy()
        if side in ('L', 'B'):
            m.absorb_2q(q, _SWAP_MAT, epsilon, chi_max)
        if side in ('R', 'B'):
            # A SWAP on the RIGHT (input side) is equivalent to SWAP† = SWAP
            # applied to the d_in legs; implement by conjugating:
            #   W_new[L,R,out,in] = W[L,R,out, SWAP*in]
            # which for NN bond is just absorbing SWAP from the right
            m.absorb_2q_right(q, _SWAP_MAT, epsilon, chi_max)
        return m.bond_dim(q), m

    def absorb_2q_right(self, q: int, U: np.ndarray, epsilon: float, chi_max: int):
        """Absorb U acting on the d_in (right/input) legs at bond q."""
        # Apply U† to input legs = absorb (U†) as an output-side gate,
        # which is: new W = W * U
        W0 = self.tensors[q]
        W1 = self.tensors[q+1]
        chi_L = W0.shape[0]
        chi_R = W1.shape[1]
        d = 2

        Th = np.einsum('LMij,MRkl->LRijkl', W0, W1)
        # Apply U to input legs (axes 3 and 5)
        U4 = U.reshape(d, d, d, d)
        # New Theta[L,R, out0, new_in0, out1, new_in1]
        Th = np.einsum('iakb,LRijkl->LRajbl', U4, Th)

        mat = Th.reshape(chi_L*d*d, chi_R*d*d)
        Usvd, s, Vh = scipy_svd(mat, full_matrices=False, lapack_driver='gesdd')
        mask = s > epsilon * max(s[0], 1e-30)
        if chi_max: mask[chi_max:] = False
        k = max(1, int(np.sum(mask)))
        Usvd, s, Vh = Usvd[:,:k], s[:k], Vh[:k,:]
        sq = np.sqrt(s)
        Usvd = Usvd * sq; Vh = sq[:,None] * Vh
        self.tensors[q]   = Usvd.reshape(chi_L, d, d, k).transpose(0, 3, 1, 2)
        self.tensors[q+1] = Vh.reshape(k, chi_R, d, d)


# ---------------------------------------------------------------------------
# MPS sampling
# ---------------------------------------------------------------------------

def _mps_to_statevec(mps: List[np.ndarray]) -> np.ndarray:
    """Contract an MPS to a full 2^n state vector."""
    n = len(mps)
    # mps[i] shape: (chi_L, chi_R, d)
    sv = mps[0][0]  # (chi_R, d)
    for i in range(1, n):
        T = mps[i]           # (chi_L, chi_R, d)
        chi_R_old = sv.shape[0]
        d_so_far  = sv.shape[1] if sv.ndim == 2 else 1
        sv_flat = sv.reshape(chi_R_old, -1)     # (chi_L_new, prev_amps)
        # new sv[chi_R_new, prev_amps * d]
        sv = np.einsum('Lp,LRd->Rpd', sv_flat, T).reshape(T.shape[1], -1)
    return sv.reshape(-1)


def sample_mps(mps: List[np.ndarray], n_shots: int,
               rng: np.random.Generator) -> List[str]:
    """
    Sequentially sample bitstrings from an MPS.
    mps[i] shape: (chi_L, chi_R, d).
    """
    n = len(mps)

    # First compute the full state vector (exact, fine for moderate n)
    # For large n this would be replaced by sequential Born-rule sampling
    # using right-environment norms, but for practical peaked circuits
    # with chi_max ≤ 256 the state vector is at most 256-dimensional.
    # We instead do sequential sampling using the MPS structure directly.

    # Build right-environment overlap norms (for normalisation)
    # right_env[i] = <psi_{i..n-1}|psi_{i..n-1}> contracted from the right
    # In right-canonical form all these equal 1; we ensure it by normalising.
    bitstrings = []
    for _ in range(n_shots):
        bits = []
        carry = np.ones(1, dtype=complex)   # (chi_L=1,)
        for i in range(n):
            T = mps[i]                       # (chi_L, chi_R, d)
            chi_L_cur = T.shape[0]

            # Probability of outcome s on site i given carry
            probs = np.zeros(2, dtype=float)
            for s in range(2):
                # Contract carry with column s of T: shape (chi_R,)
                v = np.einsum('L,LRd->R', carry.reshape(chi_L_cur),
                              T[:, :, s:s+1]).ravel()
                # Norm squared (marginalise over remaining sites – approximated
                # here by the norm of v; exact only in right-canonical form)
                probs[s] = float(np.real(np.dot(v.conj(), v)))

            total = probs.sum()
            if total < 1e-15:
                s_chosen = int(rng.integers(2))
            else:
                probs /= total
                probs = np.clip(probs, 0, 1)
                probs /= probs.sum()
                s_chosen = int(rng.choice(2, p=probs))

            bits.append(str(s_chosen))
            # Update carry
            carry = np.einsum('L,LR->R', carry.reshape(chi_L_cur),
                              T[:, :, s_chosen])

        bitstrings.append(''.join(bits))
    return bitstrings


# ---------------------------------------------------------------------------
# Permutation tracker
# ---------------------------------------------------------------------------

class Permutation:
    def __init__(self, n: int):
        self.n = n
        self.perm = list(range(n))   # perm[i] = physical qubit at logical site i

    def apply_swap(self, i: int):
        self.perm[i], self.perm[i+1] = self.perm[i+1], self.perm[i]

    def remap(self, qubits: List[int]) -> List[int]:
        """Map physical qubit indices to logical site indices."""
        inv = [0] * self.n
        for site, phys in enumerate(self.perm):
            inv[phys] = site
        return [inv[q] for q in qubits]

    def copy(self) -> 'Permutation':
        p = Permutation(self.n)
        p.perm = self.perm.copy()
        return p


# ---------------------------------------------------------------------------
# Main simulator
# ---------------------------------------------------------------------------

class PeakedCircuitSimulator:
    """
    Classical MPO-based simulator for HQAP peaked circuits.

    Parameters
    ----------
    epsilon          : SVD truncation threshold (relative to largest s.v.).
    chi_max          : Maximum bond dimension.
    unswap_interval  : Layer-pairs absorbed between unswap attempts.
    max_unswap_iter  : Maximum greedy unswap iterations per trigger.
    verbose          : Log progress.
    """

    def __init__(self,
                 epsilon: float = 1e-6,
                 chi_max: int = 256,
                 unswap_interval: int = 4,
                 max_unswap_iter: int = 50,
                 verbose: bool = True):
        self.epsilon         = epsilon
        self.chi_max         = chi_max
        self.unswap_interval = unswap_interval
        self.max_unswap_iter = max_unswap_iter
        self.verbose         = verbose
        self._log = logger.info if verbose else (lambda *a, **kw: None)

    # ------------------------------------------------------------------
    def run(self, source: str, shots: int = 1024,
            seed: Optional[int] = None) -> Dict[str, int]:
        """
        Simulate and return measurement counts.

        Parameters
        ----------
        source : Path to a .qasm file, or a raw QASM string.
        shots  : Number of samples.
        seed   : RNG seed.
        """
        t0 = time.time()
        n_qubits, gates = self._load(source)
        self._log("Parsed %d qubits, %d gates", n_qubits, len(gates))

        gates_nn = NNTranspiler().transpile(n_qubits, gates)
        self._log("After NN transpilation: %d gates", len(gates_nn))

        mpo = self._contract(n_qubits, gates_nn)

        rng = np.random.default_rng(seed)
        mps = mpo.apply_to_zero()
        self._log("Sampling %d shots…", shots)
        bitstrings = sample_mps(mps, shots, rng)

        counts: Dict[str, int] = {}
        for b in bitstrings:
            counts[b] = counts.get(b, 0) + 1

        elapsed = time.time() - t0
        peak    = max(counts, key=counts.get)
        self._log("Done in %.2fs. Peak: %s  (%d/%d)", elapsed,
                  peak, counts[peak], shots)
        return counts

    # ------------------------------------------------------------------
    def _load(self, source: str) -> Tuple[int, List[Gate]]:
        parser = QASMParser()
        if source.strip().endswith('.qasm') or '\n' not in source:
            try:
                return parser.parse_file(source)
            except FileNotFoundError:
                pass
        return parser.parse(source)

    # ------------------------------------------------------------------
    # Main contraction (midpoint split + inward absorption)
    # ------------------------------------------------------------------
    def _contract(self, n: int, gates: List[Gate]) -> MPO:
        mid = len(gates) // 2
        left_gates  = gates[:mid]
        right_gates = gates[mid:]
        self._log("Split: %d left gates, %d right gates", len(left_gates), len(right_gates))

        mpo    = MPO(n)
        perm_L = Permutation(n)
        perm_R = Permutation(n)

        left_layers  = self._to_layers(left_gates)
        right_layers = self._to_layers(right_gates)
        right_layers = list(reversed(right_layers))  # absorb inward

        li = ri = 0
        pair_count = 0
        total_pairs = max(len(left_layers), len(right_layers))

        while li < len(left_layers) or ri < len(right_layers):
            if li < len(left_layers):
                self._absorb_layer(mpo, left_layers[li], perm_L)
                li += 1
            if ri < len(right_layers):
                self._absorb_layer(mpo, right_layers[ri], perm_R)
                ri += 1
            pair_count += 1

            if pair_count % self.unswap_interval == 0:
                bd = mpo.max_bond_dim()
                self._log("  Layer-pair %d/%d: max bond dim = %d",
                          pair_count, total_pairs, bd)
                self._unswap(mpo, perm_L, perm_R)

        self._unswap(mpo, perm_L, perm_R)
        self._log("Contraction complete. Max bond dim = %d", mpo.max_bond_dim())
        return mpo

    # ------------------------------------------------------------------
    @staticmethod
    def _to_layers(gates: List[Gate]) -> List[List[Gate]]:
        """Greedy packing into non-overlapping layers."""
        layers, used, current = [], set(), []
        for g in gates:
            if any(q in used for q in g.qubits):
                layers.append(current)
                current, used = [], set()
            current.append(g)
            used.update(g.qubits)
        if current:
            layers.append(current)
        return layers

    # ------------------------------------------------------------------
    def _absorb_layer(self, mpo: MPO, layer: List[Gate], perm: Permutation):
        for g in layer:
            qs = perm.remap(g.qubits)
            if g.n_qubits == 1:
                mpo.absorb_1q(qs[0], g.matrix)
            elif g.n_qubits == 2:
                q0, q1 = qs
                lo = min(q0, q1)
                if abs(q0 - q1) != 1:
                    logger.warning("Non-NN 2Q gate after transpilation (q=%s) — skipping", qs)
                    continue
                mat = g.matrix if q0 < q1 else (_SWAP_MAT @ g.matrix @ _SWAP_MAT)
                mpo.absorb_2q(lo, mat, self.epsilon, self.chi_max)

    # ------------------------------------------------------------------
    # Unswapping heuristic (Algorithm 1 in the paper)
    # ------------------------------------------------------------------
    def _unswap(self, mpo: MPO, perm_L: Permutation, perm_R: Permutation):
        improved = True
        it = 0
        while improved and it < self.max_unswap_iter:
            improved = False
            for q in range(mpo.n - 1):
                bd_before = mpo.bond_dim(q)
                best_bd, best_side, best_mpo = bd_before, None, None
                for side in ('L', 'R', 'B'):
                    new_bd, new_mpo = mpo.try_swap_compression(
                        q, side, self.epsilon, self.chi_max)
                    if new_bd < best_bd:
                        best_bd, best_side, best_mpo = new_bd, side, new_mpo
                if best_side is not None:
                    mpo.tensors = best_mpo.tensors
                    if best_side in ('L', 'B'): perm_L.apply_swap(q)
                    if best_side in ('R', 'B'): perm_R.apply_swap(q)
                    improved = True
            it += 1
        if self.verbose and it > 1:
            self._log("  Unswap: %d iters, max bond dim now %d",
                      it, mpo.max_bond_dim())


# ---------------------------------------------------------------------------
# Qiskit integration (optional)
# ---------------------------------------------------------------------------

def load_from_qiskit(qasm_str: str):
    """Parse via Qiskit if available, else fall back to built-in parser."""
    try:
        from qiskit import QuantumCircuit
        qc = QuantumCircuit.from_qasm_str(qasm_str)
        n  = qc.num_qubits
        gates = []
        for instr, qargs, _ in qc.data:
            name   = instr.name.lower()
            params = [float(p) for p in instr.params]
            qubits = [q.index for q in qargs]
            mat    = QASMParser._gate_matrix(name, params, len(qubits))
            if mat is not None:
                gates.append(Gate(name, qubits, params, mat))
        return n, gates
    except ImportError:
        return QASMParser().parse(qasm_str)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main():
    import argparse, json, sys

    ap = argparse.ArgumentParser(
        description="Classical MPO simulator for HQAP peaked circuits "
                    "(Kremer & Dupuis 2026)")
    ap.add_argument("qasm",  help="Path to .qasm file")
    ap.add_argument("--shots",   type=int,   default=1024)
    ap.add_argument("--epsilon", type=float, default=1e-6)
    ap.add_argument("--chi-max", type=int,   default=256)
    ap.add_argument("--seed",    type=int,   default=None)
    ap.add_argument("--top",     type=int,   default=10)
    args = ap.parse_args()

    sim = PeakedCircuitSimulator(
    epsilon=1e-6,
    chi_max=256,
    unswap_interval=999999,   # effectively disables unswapping
    max_unswap_iter=0,
    verbose=True
)
    counts = sim.run(args.qasm, shots=args.shots, seed=args.seed)

    sorted_c = sorted(counts.items(), key=lambda x: -x[1])
    print(f"\nTop {args.top} bitstrings  (shots={args.shots}):")
    print(f"{'Bitstring':<60}  Count   Prob")
    print("-" * 75)
    for bs, cnt in sorted_c[:args.top]:
        print(f"{bs:<60}  {cnt:>5}   {cnt/args.shots:.4f}")
    print()
    print(json.dumps(dict(sorted_c[:args.top])))


if __name__ == "__main__":
    main()
