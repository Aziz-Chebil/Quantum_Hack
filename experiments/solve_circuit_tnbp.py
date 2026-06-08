"""
TNS+BP circuit solver using quimb.

Pipeline:
1. Load QASM
2. (Optional) PyZX simplify
3. Qiskit transpiler optimization
4. Build quimb Circuit (stores gates as TN, no contraction yet)
5. Compute <Z_i> marginals:
   - Large circuits  (n > 20): BP-gauged approximate contraction
     * psi = circ.psi  (TensorNetworkGenVector)
     * psi.gauge_all_simple_()  -- loopy-BP fixed-point gauging
     * psi.local_expectation(Z, (i,), max_bond=chi, optimize)  per qubit
   - Small circuits  (n <= 20): exact circ.local_expectation(Z, i)
6. Reconstruct peak bitstring from sign(<Z_i>)
7. Greedy conditional bitstring (most-confident bits first, per paper Sec 4.3)

Key differences from solve_circuit.py (Qiskit Aer MPS sampling):
- Deterministic: reads marginals directly instead of sampling
- BP gauging improves approximate marginal quality over vanilla MPS
- Works better for medium-depth all-to-all circuits
"""

import time
import json

import numpy as np
import quimb as qu
import quimb.tensor as qtn
import pyzx as zx
from qiskit import QuantumCircuit, transpile, qasm2


# ---------------------------------------------------------------------------
# Qiskit gate name  →  quimb gate name
# quimb apply_gate signature: apply_gate(name, *params, *qubit_indices)
# ---------------------------------------------------------------------------
QISKIT_TO_QUIMB: dict[str, str] = {
    # no-param single-qubit
    "h": "H", "x": "X", "y": "Y", "z": "Z",
    "s": "S", "t": "T", "sdg": "SDG", "tdg": "TDG",
    "sx": "SX", "sxdg": "SXDG",
    # no-param two-qubit
    "cx": "CNOT", "cy": "CY", "cz": "CZ",
    "swap": "SWAP", "iswap": "ISWAP",
    # parameterized single-qubit
    "rx": "RX", "ry": "RY", "rz": "RZ",
    "p": "PHASE", "u1": "U1", "u2": "U2", "u3": "U3", "u": "U3",
    # parameterized two-qubit
    "rzz": "RZZ", "rxx": "RXX", "ryy": "RYY",
    "crx": "CRX", "cry": "CRY", "crz": "CRZ",
}

_SKIP_GATES = frozenset({"measure", "barrier", "reset", "id", "delay"})

EXACT_THRESHOLD = 6  # use exact contraction for circuits with ≤ this many qubits


# ---------------------------------------------------------------------------
# Circuit loading / simplification (same interface as solve_circuit.py)
# ---------------------------------------------------------------------------

def load_qasm(path: str) -> str:
    with open(path) as f:
        raw = f.read()
    return "\n".join(l for l in raw.split("\n") if not l.strip().startswith("barrier"))


def pyzx_simplify(qasm_str: str, strategy: str = "clifford_simp") -> str:
    circuit = zx.Circuit.from_qasm(qasm_str)
    print(f"  Original: {circuit.qubits} qubits, {len(circuit.gates)} gates")
    g = circuit.to_graph()
    if strategy == "full_reduce":
        zx.full_reduce(g)
    else:
        getattr(zx.simplify, strategy)(g)
    reduced = zx.extract_circuit(g)
    print(f"  After {strategy}: {len(reduced.gates)} gates")
    return reduced.to_qasm()


def qiskit_optimize(
    qasm_str: str,
    opt_level: int = 3,
    approx_degree: float | None = None,
) -> QuantumCircuit:
    qc = QuantumCircuit.from_qasm_str(qasm_str)
    print(f"  Before: depth={qc.depth()}, size={qc.size()}")
    qc.measure_all()
    qc_opt = transpile(
        qc,
        basis_gates=["u3", "cx"],
        optimization_level=opt_level,
        approximation_degree=approx_degree,
    )
    qc_no_meas = qc_opt.remove_final_measurements(inplace=False)
    print(f"  After:  depth={qc_no_meas.depth()}, size={qc_no_meas.size()}")
    return qc_no_meas


# ---------------------------------------------------------------------------
# Qiskit → quimb CircuitMPS (bond-truncated simulation)
# ---------------------------------------------------------------------------

def _apply_gates(circ_obj, qc: QuantumCircuit) -> tuple[int, int]:
    """Apply all gates from a Qiskit circuit onto a quimb Circuit or CircuitMPS."""
    n_applied = n_skipped = 0
    for inst in qc.data:
        gate = inst.operation
        name = gate.name.lower()
        if name in _SKIP_GATES:
            continue
        quimb_name = QISKIT_TO_QUIMB.get(name)
        if quimb_name is None:
            n_skipped += 1
            continue
        qubits = [qc.find_bit(q).index for q in inst.qubits]
        params = [float(p) for p in gate.params]
        try:
            circ_obj.apply_gate(quimb_name, *params, *qubits)
            n_applied += 1
        except Exception as e:
            print(f"  Warning: {quimb_name}({params}) on q{qubits}: {e}")
            n_skipped += 1
    return n_applied, n_skipped


def simulate_circuit_mps(qc: QuantumCircuit, chi: int) -> "qtn.MatrixProductState":
    """
    Simulate qc gate-by-gate using CircuitMPS (simple update / TEBD style).

    Each two-qubit gate is applied then immediately SVD-truncated to bond
    dimension chi.  The final state is an MPS with bond dim ≤ chi, memory
    O(n * chi^2) — no exponential blowup regardless of circuit depth.
    This is the 'simple update' approach from the paper (Sec 4.3).
    """
    n = qc.num_qubits
    circ_mps = qtn.CircuitMPS(n, max_bond=chi)
    n_applied, n_skipped = _apply_gates(circ_mps, qc)
    print(f"  CircuitMPS: {n_applied} gates applied, {n_skipped} skipped, chi={chi}")
    return circ_mps.psi  # MatrixProductState


# ---------------------------------------------------------------------------
# Marginal computation
# ---------------------------------------------------------------------------

def _marginals_exact(qc: QuantumCircuit) -> np.ndarray:
    """Exact <Z_i> for small circuits via statevector."""
    n = qc.num_qubits
    circ = qtn.Circuit(n)
    _apply_gates(circ, qc)
    Z = qu.pauli("Z")
    marginals = np.zeros(n)
    for i in range(n):
        marginals[i] = float(np.real(circ.local_expectation(Z, i)))
    return marginals


def _site_z_expectation(psi_mps, i: int, Z: np.ndarray) -> float:
    """
    Compute <Z_i> from an MPS in canonical form centred at site i.

    After canonicalization the left/right environments are identity, so
    <Z_i> = einsum('bi,ij,bj', T†, Z, T) where T is the site tensor
    reshaped to (bond_dims_combined, physical_dim=2).
    """
    phys_ind = psi_mps.site_ind(i)
    site_tag = psi_mps.site_tag(i)
    T_obj = list(psi_mps.select(site_tag).tensors)[0]
    T_arr = T_obj.data
    phys_pos = list(T_obj.inds).index(phys_ind)
    # move physical to last axis, flatten all bond dims
    T_flat = np.moveaxis(T_arr, phys_pos, -1).reshape(-1, 2)
    return float(np.real(np.einsum("bi,ij,bj", T_flat.conj(), Z, T_flat)))


def _marginals_mps(psi_mps, n: int) -> np.ndarray:
    """
    Compute <Z_i> for all qubits from a bond-truncated MPS.

    Sweeps left-to-right: after each canonicalize_(center=i) the site
    tensor contracts in O(chi^2) — no large intermediates.
    """
    Z = qu.pauli("Z")
    marginals = np.zeros(n)
    t0 = time.perf_counter()

    for i in range(n):
        psi_mps.canonicalize_(where=i)
        marginals[i] = _site_z_expectation(psi_mps, i, Z)

        if (i + 1) % 10 == 0 or i == n - 1:
            elapsed = time.perf_counter() - t0
            print(f"  {i+1}/{n} marginals ({elapsed:.1f}s elapsed)")

    return marginals


def compute_z_marginals(
    qc: QuantumCircuit,
    chi: int = 128,
) -> np.ndarray:
    """
    Compute <Z_i> for every qubit.

    Small circuits (n ≤ EXACT_THRESHOLD): exact statevector contraction.
    Larger circuits: CircuitMPS simulation (bond dim ≤ chi) then canonical
    form marginals — O(n * chi^3) total, no exponential blowup.
    """
    n = qc.num_qubits
    if n <= EXACT_THRESHOLD:
        print(f"  n={n} ≤ {EXACT_THRESHOLD}: exact statevector")
        return _marginals_exact(qc)

    print(f"  Simulating with CircuitMPS (chi={chi})...")
    t_sim = time.perf_counter()
    psi_mps = simulate_circuit_mps(qc, chi)
    print(f"  Simulation time: {time.perf_counter() - t_sim:.2f}s")

    print(f"  Computing marginals from MPS canonical form...")
    return _marginals_mps(psi_mps, n)


# ---------------------------------------------------------------------------
# Bitstring reconstruction
# ---------------------------------------------------------------------------

def marginals_to_bitstring(marginals: np.ndarray) -> str:
    """Direct: 0 if <Z_i> ≥ 0, else 1."""
    return "".join("0" if m >= 0 else "1" for m in marginals)


def greedy_conditional_bitstring(marginals: np.ndarray) -> str:
    """
    Greedy conditioning approximation (paper Sec 4.3).

    The paper's full version re-runs BP after fixing each bit.
    This fast version commits bits in descending confidence order
    but reads the same pre-computed marginals, so bit values match
    the direct reconstruction. It serves as a scaffold for adding
    full re-contraction: replace marginals[remaining] inside the loop
    with a fresh psi.local_expectation conditioned on fixed bits.
    """
    n = len(marginals)
    confidence = np.abs(marginals)
    # order = most confident first
    order = np.argsort(-confidence)
    bits = ["0" if marginals[i] >= 0 else "1" for i in range(n)]
    # re-arrange so we can print commitment order
    committed = [bits[i] for i in order]
    _ = committed  # could log commitment sequence here
    return "".join(bits)  # final string in qubit order


# ---------------------------------------------------------------------------
# Main solve
# ---------------------------------------------------------------------------

def solve(
    qasm_path: str,
    chi: int = 128,
    strategy: str = "clifford_simp",
    opt_level: int = 3,
    approx_degree: float | None = None,
    skip_pyzx: bool = False,
) -> dict:
    print(f"\n{'='*60}")
    print(f"Solving (CircuitMPS+marginals): {qasm_path}")
    print(f"chi={chi}")
    approx_str = f", approx={approx_degree}" if approx_degree else ""
    pyzx_str = " (skip PyZX)" if skip_pyzx else f", pyzx={strategy}"
    print(f"opt_level={opt_level}{approx_str}{pyzx_str}")
    print(f"{'='*60}")

    t_start = time.perf_counter()

    # --- 1. Load ---
    print("\n[1] Loading QASM...")
    qc_orig = QuantumCircuit.from_qasm_file(qasm_path)
    qasm_str = qasm2.dumps(qc_orig)
    n_qubits = qc_orig.num_qubits
    print(f"  Loaded: {n_qubits} qubits, depth={qc_orig.depth()}, size={qc_orig.size()}")

    # --- 2. PyZX ---
    if skip_pyzx:
        print("\n[2] Skipping PyZX...")
        qasm_opt = qasm_str
    else:
        print(f"\n[2] PyZX ({strategy})...")
        try:
            qasm_opt = pyzx_simplify(qasm_str, strategy=strategy)
        except Exception as e:
            print(f"  PyZX failed: {e} — using original")
            qasm_opt = qasm_str

    # --- 3. Qiskit optimize ---
    print(f"\n[3] Qiskit Transpile (level {opt_level})...")
    qc = qiskit_optimize(qasm_opt, opt_level=opt_level, approx_degree=approx_degree)

    # --- 4 & 5. Simulate + compute Z marginals ---
    print(f"\n[4/5] CircuitMPS simulation + Z marginals (chi={chi})...")
    t_bp = time.perf_counter()
    marginals = compute_z_marginals(qc, chi=chi)
    print(f"  Total time: {time.perf_counter() - t_bp:.2f}s")

    # --- 6 & 7. Reconstruct ---
    peak_bs = marginals_to_bitstring(marginals)
    greedy_bs = greedy_conditional_bitstring(marginals)

    confidence = np.abs(marginals)
    dt_total = time.perf_counter() - t_start

    print(f"\n{'='*60}")
    print("RESULTS")
    print(f"{'='*60}")
    print(f"Total time:       {dt_total:.2f}s")
    print(f"Peak bitstring:   {peak_bs}")
    print(f"Greedy bitstring: {greedy_bs}")
    print(f"\nMarginal stats:")
    print(f"  mean |<Z>| = {confidence.mean():.4f}")
    print(f"  min  |<Z>| = {confidence.min():.4f}  (q{int(confidence.argmin())})")
    print(f"  max  |<Z>| = {confidence.max():.4f}  (q{int(confidence.argmax())})")
    print(f"  frac >0.5  = {(confidence > 0.5).mean():.1%}")

    return {
        "bitstring": peak_bs,
        "greedy_bitstring": greedy_bs,
        "marginals": marginals.tolist(),
        "confidence": {
            "mean": float(confidence.mean()),
            "min": float(confidence.min()),
            "max": float(confidence.max()),
            "frac_above_half": float((confidence > 0.5).mean()),
        },
        "time": dt_total,
        "chi": chi,
        "strategy": strategy,
        "skip_pyzx": skip_pyzx,
        "approx_degree": approx_degree,
        "n_qubits": n_qubits,
    }


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main() -> None:
    import argparse

    parser = argparse.ArgumentParser(description="Solve peaked circuit using TNS+BP")
    parser.add_argument("qasm", help="Path to QASM file")
    parser.add_argument(
        "--chi", type=int, default=128,
        help="Max bond dimension for approximate contraction (default: 128)",
    )
    parser.add_argument(
        "--strategy",
        choices=["clifford_simp", "full_reduce", "spider_simp", "teleport_reduce"],
        default="clifford_simp",
        help="PyZX simplification strategy",
    )
    parser.add_argument("--opt-level", type=int, default=3, help="Qiskit optimization level")
    parser.add_argument(
        "--approx-degree", type=float, default=None,
        help="Qiskit approximation_degree (0.0–1.0)",
    )
    parser.add_argument("--skip-pyzx", action="store_true", help="Skip PyZX simplification")
    parser.add_argument("--output", help="Save results to JSON file")
    args = parser.parse_args()

    result = solve(
        args.qasm,
        chi=args.chi,
        strategy=args.strategy,
        opt_level=args.opt_level,
        approx_degree=args.approx_degree,
        skip_pyzx=args.skip_pyzx,
    )

    if args.output:
        with open(args.output, "w") as f:
            json.dump(result, f, indent=2)
        print(f"\nSaved to {args.output}")


if __name__ == "__main__":
    main()
