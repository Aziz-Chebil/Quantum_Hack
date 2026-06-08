"""
Batch solver for all challenge circuits.

Strategy per circuit size:
  ≤ 28 qubits  → exact statevector (local, fast, always correct)
  29-32 qubits → exact statevector (needs LUMI 64 GB, marked for remote)
  > 32 qubits  → mean-field (fast approximation; may be wrong on ambiguous bits)

Run locally:   python solve_all.py
Run on LUMI:   python solve_all.py --remote  (uses statevector for all ≤32q)
"""

import argparse
import glob
import json
import os
import time
from pathlib import Path

import numpy as np
from qiskit import QuantumCircuit

# Re-use helpers from solve_circuit
from solve_circuit import mean_field_solve, statevector_solve


def solve_one(qasm_path: str, remote: bool = False) -> dict:
    qc = QuantumCircuit.from_qasm_file(qasm_path)
    n = qc.num_qubits

    # Mean-field always (instant, any size)
    mf_bitstring, prob1 = mean_field_solve(qasm_path)
    confidence = float(np.abs(prob1 - 0.5).mean())
    ambiguous_idx = [i for i, p in enumerate(prob1) if abs(p - 0.5) < 0.1]
    ambiguous_probs = {i: round(float(prob1[i]), 4) for i in ambiguous_idx}

    exact_bitstring = None
    peak_prob = None
    limit = 32 if remote else 28

    if n <= limit:
        try:
            exact_bitstring, peak_prob = statevector_solve(qasm_path, shots=8192)
        except Exception as e:
            print(f"    Statevector failed: {e}")

    final = exact_bitstring if exact_bitstring is not None else mf_bitstring
    method = "statevector" if exact_bitstring is not None else "mean_field"

    return {
        "file": os.path.basename(qasm_path),
        "qubits": n,
        "bitstring": final,
        "method": method,
        "peak_prob": round(peak_prob, 4) if peak_prob else None,
        "mean_field": mf_bitstring,
        "mf_confidence": round(confidence, 3),
        "ambiguous_qubits": ambiguous_idx,
        "ambiguous_probs": ambiguous_probs,
        "mf_correct": (exact_bitstring == mf_bitstring) if exact_bitstring else None,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--circuits", default="circuits/*.qasm")
    parser.add_argument("--output", default="all_results.json")
    parser.add_argument("--remote", action="store_true",
                        help="On LUMI: use statevector for ≤32 qubit circuits")
    args = parser.parse_args()

    paths = sorted(glob.glob(args.circuits))
    if not paths:
        print(f"No QASM files found matching {args.circuits}")
        return

    print(f"Found {len(paths)} circuits\n")
    print(f"{'Circuit':<25} {'Qubits':>6} {'Method':<14} {'MF conf':>8} {'Ambig':>6}  Bitstring")
    print("-" * 110)

    results = []
    t_total = time.perf_counter()

    for path in paths:
        t0 = time.perf_counter()
        r = solve_one(path, remote=args.remote)
        dt = time.perf_counter() - t0

        match_str = ""
        if r["mf_correct"] is not None:
            match_str = " OK" if r["mf_correct"] else f" DIFF:{sum(a!=b for a,b in zip(r['mean_field'], r['bitstring']))}bits"

        print(f"{r['file']:<25} {r['qubits']:>6} {r['method']:<14} {r['mf_confidence']:>8.3f} {len(r['ambiguous_qubits']):>6}  {r['bitstring']}{match_str}  [{dt:.1f}s]")

        if r["ambiguous_qubits"]:
            print(f"  {'Ambiguous qubits:':<20} {r['ambiguous_probs']}")

        results.append(r)

    print(f"\nTotal time: {time.perf_counter()-t_total:.1f}s")

    # Summary of mean-field accuracy on small circuits
    verified = [r for r in results if r["mf_correct"] is not None]
    if verified:
        correct = sum(r["mf_correct"] for r in verified)
        print(f"\nMean-field accuracy on exactly-solvable circuits: {correct}/{len(verified)}")

    with open(args.output, "w") as f:
        json.dump(results, f, indent=2)
    print(f"Results saved to {args.output}")

    # Print just the answers (for CTF submission)
    print("\n--- ANSWERS ---")
    for r in sorted(results, key=lambda x: (x["qubits"], x["file"])):
        print(f"{r['file']}: {r['bitstring']}")


if __name__ == "__main__":
    main()
