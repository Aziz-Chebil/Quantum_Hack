"""
greedy_marginal.py — Greedy iterative marginal attack for peaked quantum circuits.

Algorithm (paper §4.3):
  1. Run circuit ONCE as MPS → collect `shots` samples (the "pool")
  2. For every unfixed qubit, compute <Z_i> = P(bit=0) - P(bit=1)
  3. Pick the qubit with the highest |<Z_i>|  (most confident)
  4. Record its predicted bit; filter pool to shots that agree with that bit
  5. Repeat from step 2 until all qubits are fixed

Why this beats independent marginals: once an ambiguous qubit is fixed, the
remaining pool is conditioned on that outcome, so correlated qubits benefit.

Output format: Qiskit convention — qubit 0 is the RIGHTMOST character.
  e.g. "001" means qubit 0 = 1, qubit 1 = 0, qubit 2 = 0.

Usage:
  python greedy_marginal.py circuits/challenge-8_1.qasm
  python greedy_marginal.py circuits/challenge-24_29.qasm --bond-dim 256 --shots 200000
  python greedy_marginal.py circuits/challenge-36_15.qasm --bond-dim 128 --shots 100000 --min-pool 200
"""
from __future__ import annotations
import argparse
import time
import numpy as np
from qiskit import QuantumCircuit
from qiskit_aer import AerSimulator


# ---------------------------------------------------------------------------
# Circuit loading
# ---------------------------------------------------------------------------

def load_circuit(path: str) -> QuantumCircuit:
    return QuantumCircuit.from_qasm_file(path)


# ---------------------------------------------------------------------------
# MPS simulation
# ---------------------------------------------------------------------------

def run_mps(circuit: QuantumCircuit, bond_dim: int, shots: int) -> dict[str, int]:
    """Simulate the circuit with Qiskit Aer MPS and return shot counts."""
    meas = circuit.copy()
    meas.measure_all()
    sim = AerSimulator(
        method="matrix_product_state",
        matrix_product_state_max_bond_dimension=bond_dim,
        matrix_product_state_truncation_threshold=1e-14,
    )
    result = sim.run(meas, shots=shots).result()
    return result.get_counts()


def expand_counts(counts: dict[str, int]) -> list[str]:
    """
    Expand a counts dict into a flat list of bitstrings.
    Spaces in Qiskit bitstrings are stripped.
    """
    pool: list[str] = []
    for bs, cnt in counts.items():
        bs_clean = bs.replace(" ", "")
        pool.extend([bs_clean] * cnt)
    return pool


# ---------------------------------------------------------------------------
# Marginal computation
# ---------------------------------------------------------------------------

def compute_z_marginals(pool: list[str], n: int) -> np.ndarray:
    """
    Compute <Z_i> for each qubit from a pool of bitstrings.

    Qiskit bitstring convention: rightmost character = qubit 0.
      bs[-(i+1)]  is the bit for qubit i.

    Returns z[i] = P(qubit_i = 0) - P(qubit_i = 1).
      z[i] > 0  →  qubit i more likely |0>
      z[i] < 0  →  qubit i more likely |1>
    """
    if not pool:
        return np.zeros(n)
    z = np.zeros(n)
    for bs in pool:
        for i in range(n):
            z[i] += 1 if bs[-(i + 1)] == "0" else -1
    return z / len(pool)


# ---------------------------------------------------------------------------
# Core greedy algorithm
# ---------------------------------------------------------------------------

def greedy_marginal_attack(
    circuit: QuantumCircuit,
    bond_dim: int,
    shots: int,
    min_pool: int,
    verbose: bool,
) -> tuple[str, list[dict]]:
    """
    Run the greedy iterative marginal attack.

    Returns:
        peak  — predicted peak bitstring in Qiskit format (qubit 0 rightmost)
        trace — list of dicts, one per fixed qubit, useful for debugging
    """
    n = circuit.num_qubits

    if verbose:
        print(f"  Running MPS  (n={n}, bond_dim={bond_dim}, shots={shots:,}) ...")

    t0 = time.perf_counter()
    counts = run_mps(circuit, bond_dim, shots)
    pool = expand_counts(counts)
    mps_elapsed = time.perf_counter() - t0

    if verbose:
        print(f"  MPS done in {mps_elapsed:.1f}s  |  {len(counts)} unique bitstrings")

    full_pool = pool          # kept as fallback if the pool drains
    determined: dict[int, str] = {}
    remaining = list(range(n))
    trace: list[dict] = []

    step = 0
    while remaining:
        step += 1
        z = compute_z_marginals(pool, n)

        # Most confident undetermined qubit
        best_qubit = max(remaining, key=lambda i: abs(z[i]))
        predicted_bit = "0" if z[best_qubit] >= 0 else "1"
        confidence = abs(z[best_qubit])

        determined[best_qubit] = predicted_bit
        remaining.remove(best_qubit)

        trace.append({
            "step":       step,
            "qubit":      best_qubit,
            "bit":        predicted_bit,
            "z":          round(float(z[best_qubit]), 4),
            "confidence": round(confidence, 4),
            "pool_size":  len(pool),
        })

        if verbose:
            print(
                f"    step {step:2d}  qubit {best_qubit:2d} -> '{predicted_bit}'  "
                f"|<Z>| = {confidence:.4f}  pool = {len(pool):,}"
            )

        if not remaining:
            break

        # Condition: keep only shots where qubit `best_qubit` matches our prediction
        new_pool = [bs for bs in pool if bs[-(best_qubit + 1)] == predicted_bit]

        if len(new_pool) < min_pool:
            if verbose:
                print(
                    f"    Pool too small ({len(new_pool)} < {min_pool}) — "
                    f"falling back to full pool for {len(remaining)} remaining qubits"
                )
            z_fallback = compute_z_marginals(full_pool, n)
            for i in remaining:
                determined[i] = "0" if z_fallback[i] >= 0 else "1"
            break

        pool = new_pool

    # Build Qiskit-format bitstring: qubit n-1 leftmost, qubit 0 rightmost
    bitstring = "".join(determined[n - 1 - i] for i in range(n))
    return bitstring, trace


# ---------------------------------------------------------------------------
# Top-level entry point
# ---------------------------------------------------------------------------

def find_peak(
    qasm_path: str,
    bond_dim: int | None,
    shots: int | None,
    min_pool: int,
    verbose: bool,
) -> str:
    circuit = load_circuit(qasm_path)
    n = circuit.num_qubits
    ops = circuit.count_ops()

    if verbose:
        print(f"Circuit : {qasm_path}")
        print(f"Qubits  : {n}")
        print(f"Gates   : {dict(ops)}")
        print()

    # --- exact statevector for tiny circuits ---
    if n <= 20:
        from qiskit.quantum_info import Statevector
        if verbose:
            print("  Using exact statevector (n <= 20)")
        sv = Statevector(circuit)
        probs = sv.probabilities()
        idx = int(np.argmax(probs))
        # format() gives big-endian; [::-1] makes qubit 0 the last char (Qiskit format)
        bitstring_le = format(idx, f"0{n}b")   # qubit n-1 first
        return bitstring_le                     # already in Qiskit format

    # --- auto-select bond_dim ---
    if bond_dim is None:
        if n <= 16:
            bond_dim = 64
        elif n <= 24:
            bond_dim = 256
        elif n <= 36:
            bond_dim = 128
        else:
            bond_dim = 64
        if verbose:
            print(f"  Auto bond_dim = {bond_dim}")

    # --- auto-select shots ---
    if shots is None:
        if n <= 24:
            shots = 200_000
        elif n <= 36:
            shots = 100_000
        else:
            shots = 60_000
        if verbose:
            print(f"  Auto shots    = {shots:,}")

    if verbose:
        print()

    t0 = time.perf_counter()
    peak, trace = greedy_marginal_attack(circuit, bond_dim, shots, min_pool, verbose)
    elapsed = time.perf_counter() - t0

    if verbose:
        # Show confidence distribution
        confidences = [t["confidence"] for t in trace]
        print(f"\n  Confidence  min={min(confidences):.4f}  "
              f"mean={np.mean(confidences):.4f}  "
              f"max={max(confidences):.4f}")
        print(f"  Total time: {elapsed:.1f}s")

    return peak


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    ap = argparse.ArgumentParser(
        description="Greedy iterative marginal attack on a peaked quantum circuit",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    ap.add_argument("circuit", help="Path to .qasm file")
    ap.add_argument(
        "--bond-dim", type=int, default=None,
        help="MPS bond dimension (auto-selected by qubit count if not set)",
    )
    ap.add_argument(
        "--shots", type=int, default=None,
        help="Number of MPS shots (auto-selected by qubit count if not set)",
    )
    ap.add_argument(
        "--min-pool", type=int, default=100,
        help="Minimum pool size before falling back to full-pool marginals",
    )
    ap.add_argument(
        "--quiet", action="store_true",
        help="Print only the final peak bitstring",
    )
    args = ap.parse_args()

    t_start = time.perf_counter()
    peak = find_peak(
        qasm_path=args.circuit,
        bond_dim=args.bond_dim,
        shots=args.shots,
        min_pool=args.min_pool,
        verbose=not args.quiet,
    )
    total = time.perf_counter() - t_start

    print(f"\nPeak bitstring : {peak}")
    print(f"Total time     : {total:.1f}s")
