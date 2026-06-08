"""
Try PyZX full_reduce on challenge-40_35.qasm in native rx/rz form.
We load QASM directly (no T-gate decomposition), convert to ZX-graph, simplify,
and extract the resulting circuit. If it reduces to only a few RX(pi) gates,
those qubits are the answer.
"""
import time
import math
import pyzx as zx
from qiskit import QuantumCircuit

qasm_path = "circuits/challenge-40_35.qasm"

print("Loading circuit with PyZX...")
t0 = time.perf_counter()
try:
    circ = zx.Circuit.load(qasm_path)
    print(f"  Loaded: {circ.qubits} qubits, {len(circ.gates)} gates  ({time.perf_counter()-t0:.2f}s)")
except Exception as e:
    print(f"  PyZX load failed: {e}")
    raise

print("\nConverting to ZX-graph...")
g = circ.to_graph()
print(f"  Vertices: {g.num_vertices()}, Edges: {g.num_edges()}")

print("\nRunning full_reduce (this may take a while)...")
t1 = time.perf_counter()
zx.full_reduce(g)
print(f"  Done in {time.perf_counter()-t1:.1f}s")
print(f"  After reduce - Vertices: {g.num_vertices()}, Edges: {g.num_edges()}")

print("\nExtracting simplified circuit...")
try:
    t2 = time.perf_counter()
    simp_circ = zx.extract_circuit(g)
    print(f"  Extracted: {simp_circ.qubits} qubits, {len(simp_circ.gates)} gates  ({time.perf_counter()-t2:.1f}s)")

    # Show remaining gates
    from collections import Counter
    gate_types = Counter(g.__class__.__name__ for g in simp_circ.gates)
    print(f"  Gate types: {dict(gate_types)}")

    # Look for any XPhase(1) = X gates
    pi_gates = [(i, g) for i, g in enumerate(simp_circ.gates)
                if hasattr(g, 'phase') and abs(float(g.phase) - 1) < 0.01]
    print(f"\n  Gates with phase=pi (X gates): {len(pi_gates)}")
    for i, g in pi_gates:
        print(f"    gate[{i}]: {g}")

except Exception as e:
    print(f"  Extraction failed: {e}")
    import traceback; traceback.print_exc()
