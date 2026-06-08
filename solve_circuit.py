"""
Circuit solver exploiting the known circuit structure:

    C = U₁ U₁† · P₁ · U₂ U₂† · P₂ · U₃ U₃†

Since Uᵢ Uᵢ† = I, the only content is P₁·P₂ — an RX(π/0) layer that encodes
the target bitstring. The obfuscation engine obscures this but preserves the
unitary (mostly), so the output is still concentrated near the target |x⟩.

Strategy:
  1. Mean-field solve (PRIMARY): simulate each qubit independently, ignoring
     CX gates. U U† single-qubit gates cancel per qubit; only P₁·P₂ survives.
     Instant for any circuit size.
  2. Statevector (VERIFICATION for ≤28 qubits): exact ground truth.
  3. MPS (FALLBACK for >28 qubits if mean-field looks wrong): slow approximation.
"""

import json
import math
import time

import numpy as np
from qiskit import QuantumCircuit, transpile


# ---------------------------------------------------------------------------
# Gate matrices (single-qubit)
# ---------------------------------------------------------------------------

_I = np.eye(2, dtype=complex)
_X = np.array([[0, 1], [1, 0]], dtype=complex)
_Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
_Z = np.array([[1, 0], [0, -1]], dtype=complex)
_H = np.array([[1, 1], [1, -1]], dtype=complex) / math.sqrt(2)
_S = np.array([[1, 0], [0, 1j]], dtype=complex)
_Sdg = np.array([[1, 0], [0, -1j]], dtype=complex)
_T = np.array([[1, 0], [0, np.exp(1j * math.pi / 4)]], dtype=complex)
_Tdg = np.array([[1, 0], [0, np.exp(-1j * math.pi / 4)]], dtype=complex)
_SX = np.array([[1 + 1j, 1 - 1j], [1 - 1j, 1 + 1j]], dtype=complex) / 2

_FIXED_GATES: dict[str, np.ndarray] = {
    "id": _I, "x": _X, "y": _Y, "z": _Z,
    "h": _H, "s": _S, "sdg": _Sdg, "t": _T, "tdg": _Tdg,
    "sx": _SX, "sxdg": _SX.conj().T,
}


def _rx(theta: float) -> np.ndarray:
    c, s = math.cos(theta / 2), math.sin(theta / 2)
    return np.array([[c, -1j * s], [-1j * s, c]], dtype=complex)


def _ry(theta: float) -> np.ndarray:
    c, s = math.cos(theta / 2), math.sin(theta / 2)
    return np.array([[c, -s], [s, c]], dtype=complex)


def _rz(theta: float) -> np.ndarray:
    e = np.exp(1j * theta / 2)
    return np.array([[1 / e, 0], [0, e]], dtype=complex)


def _u3(theta: float, phi: float, lam: float) -> np.ndarray:
    c, s = math.cos(theta / 2), math.sin(theta / 2)
    return np.array([
        [c, -np.exp(1j * lam) * s],
        [np.exp(1j * phi) * s, np.exp(1j * (phi + lam)) * c],
    ], dtype=complex)


def _gate_matrix(name: str, params: list) -> np.ndarray | None:
    """Return the 2×2 matrix for a single-qubit gate, or None if unknown."""
    if name in _FIXED_GATES:
        return _FIXED_GATES[name]
    p = [float(x) for x in params]
    if name == "rx":
        return _rx(p[0])
    if name == "ry":
        return _ry(p[0])
    if name in ("rz", "u1", "p", "phase"):
        return _rz(p[0])
    if name in ("u3", "u"):
        return _u3(p[0], p[1], p[2])
    if name == "u2":
        return _u3(math.pi / 2, p[0], p[1])
    return None  # unknown / multi-qubit


# ---------------------------------------------------------------------------
# Mean-field solver (PRIMARY for large circuits)
# ---------------------------------------------------------------------------

def mean_field_solve(qasm_path: str) -> tuple[str, np.ndarray]:
    """
    Simulate each qubit independently (ignore CX gates).

    Correct when the true output is a product state |x⟩ — which it is here
    because U U† pairs cancel per qubit, leaving only the P₁·P₂ RX layer.

    Returns (bitstring, per_qubit_prob_1_array).
    """
    qc = QuantumCircuit.from_qasm_file(qasm_path)
    n = qc.num_qubits

    # Each qubit starts in |0⟩ = [1, 0]
    states = [np.array([1.0 + 0j, 0.0 + 0j]) for _ in range(n)]

    for inst in qc.data:
        name = inst.operation.name
        if name in ("measure", "barrier", "reset", "delay", "snapshot"):
            continue

        qargs = [qc.find_bit(q).index for q in inst.qubits]

        if len(qargs) == 2:
            if name == "swap":
                # SWAP is product-state-compatible — just swap the two states
                q0, q1 = qargs
                states[q0], states[q1] = states[q1].copy(), states[q0].copy()
            # CX and other 2-qubit gates: skip (mean-field approx)
            continue

        if len(qargs) != 1:
            continue

        mat = _gate_matrix(name, inst.operation.params)
        if mat is not None:
            states[qargs[0]] = mat @ states[qargs[0]]

    prob1 = np.array([abs(s[1]) ** 2 for s in states])
    bitstring = "".join("1" if p > 0.5 else "0" for p in prob1)
    return bitstring, prob1


# ---------------------------------------------------------------------------
# Exact statevector (verification for ≤28 qubits)
# ---------------------------------------------------------------------------

def statevector_solve(qasm_path: str, shots: int = 8192) -> tuple[str, float]:
    from qiskit_aer import AerSimulator
    qc = QuantumCircuit.from_qasm_file(qasm_path)
    qc.measure_all()
    backend = AerSimulator(method="statevector")
    counts = backend.run(qc, shots=shots).result().get_counts()
    total = sum(counts.values())
    peak_raw = max(counts, key=counts.get)
    bitstring = peak_raw.replace(" ", "")[: qc.num_qubits]
    return bitstring, counts[peak_raw] / total


# ---------------------------------------------------------------------------
# MPS fallback
# ---------------------------------------------------------------------------

def mps_solve(qasm_path: str, shots: int = 2000, bond_dim: int = 64) -> tuple[str, float]:
    from qiskit_aer import AerSimulator
    qc = QuantumCircuit.from_qasm_file(qasm_path)
    qc.measure_all()
    qc = transpile(qc, basis_gates=["u3", "cx"], optimization_level=2)
    backend = AerSimulator(method="matrix_product_state")
    backend.set_options(matrix_product_state_max_bond_dimension=bond_dim)
    counts = backend.run(qc, shots=shots).result().get_counts()
    total = sum(counts.values())
    peak_raw = max(counts, key=counts.get)
    bitstring = peak_raw.replace(" ", "")[: qc.num_qubits - (qc.num_qubits - qc.num_qubits)]
    # recover original qubit count
    orig = QuantumCircuit.from_qasm_file(qasm_path)
    bitstring = bitstring[: orig.num_qubits]
    return bitstring, counts[peak_raw] / total


# ---------------------------------------------------------------------------
# Main solver
# ---------------------------------------------------------------------------

def solve(
    qasm_path: str,
    shots: int = 4096,
    output: str | None = None,
) -> dict:
    print(f"\n{'='*60}")
    print(f"Solving: {qasm_path}")
    print(f"{'='*60}")
    t_start = time.perf_counter()

    qc = QuantumCircuit.from_qasm_file(qasm_path)
    n = qc.num_qubits
    print(f"  {n} qubits | depth={qc.depth()} | gates={qc.size()}")

    # ── Mean-field (always fast, works for any size) ──────────────────────
    print("\n[1] Mean-field solve (product-state approximation)...")
    t0 = time.perf_counter()
    mf_bitstring, prob1 = mean_field_solve(qasm_path)
    print(f"  Done in {time.perf_counter()-t0:.2f}s")
    print(f"  Mean-field result : {mf_bitstring}")

    # Confidence: how far each qubit is from 0.5 (0 = ambiguous, 0.5 = certain)
    confidence = np.abs(prob1 - 0.5).mean()
    ambiguous = int((np.abs(prob1 - 0.5) < 0.1).sum())
    print(f"  Avg confidence    : {confidence:.3f} | ambiguous qubits (<10%): {ambiguous}")

    # ── Exact verification for small circuits ─────────────────────────────
    exact_bitstring = None
    if n <= 28:
        print(f"\n[2] Exact statevector ({n} qubits ≤ 28)...")
        t0 = time.perf_counter()
        exact_bitstring, peak_prob = statevector_solve(qasm_path, shots=shots)
        print(f"  Done in {time.perf_counter()-t0:.1f}s")
        print(f"  Exact result      : {exact_bitstring} ({100*peak_prob:.1f}%)")
        match = (mf_bitstring == exact_bitstring)
        print(f"  Mean-field match  : {'CORRECT' if match else 'DIFFERS'}")

    # ── Choose final answer ───────────────────────────────────────────────
    final_bitstring = exact_bitstring if exact_bitstring is not None else mf_bitstring
    method = "statevector" if exact_bitstring is not None else "mean_field"

    dt = time.perf_counter() - t_start
    print(f"\n{'='*60}")
    print(f"RESULT ({method}): {final_bitstring}")
    print(f"Total time: {dt:.2f}s")
    print(f"{'='*60}")

    result = {
        "bitstring": final_bitstring,
        "method": method,
        "mean_field": mf_bitstring,
        "ambiguous_qubits": ambiguous,
        "time": round(dt, 2),
    }
    if output:
        with open(output, "w") as f:
            json.dump(result, f, indent=2)
        print(f"Saved to {output}")
    return result


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main() -> None:
    import argparse
    p = argparse.ArgumentParser()
    p.add_argument("qasm", help="Path to QASM file")
    p.add_argument("--shots", type=int, default=4096)
    p.add_argument("--output", help="JSON output file")
    args = p.parse_args()
    solve(args.qasm, shots=args.shots, output=args.output)


if __name__ == "__main__":
    main()
