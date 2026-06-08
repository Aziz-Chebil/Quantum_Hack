from qiskit import QuantumCircuit
from collections import defaultdict
import glob

def connected_components(n, adj):
    visited = set()
    components = []
    for start in range(n):
        if start not in visited:
            comp = []
            stack = [start]
            while stack:
                q = stack.pop()
                if q in visited:
                    continue
                visited.add(q)
                comp.append(q)
                stack.extend(adj.get(q, set()))
            components.append(sorted(comp))
    return sorted(components, key=lambda c: -len(c))

for fname in sorted(glob.glob("circuits/*.qasm")):
    qc = QuantumCircuit.from_qasm_file(fname)
    n = qc.num_qubits
    adj = defaultdict(set)
    cx_total = 0
    for inst in qc.data:
        if inst.operation.name in ("cx", "swap") and len(inst.qubits) == 2:
            a = qc.find_bit(inst.qubits[0]).index
            b = qc.find_bit(inst.qubits[1]).index
            adj[a].add(b)
            adj[b].add(a)
            cx_total += 1
    comps = connected_components(n, adj)
    sizes = [len(c) for c in comps]
    max_exact = sum(1 for s in sizes if s <= 28)
    print(f"{fname.split('/')[-1].split(chr(92))[-1]}: {n}q, {cx_total} CX, {len(comps)} components")
    print(f"  Sizes: {sizes}")
    if max(sizes) <= 28:
        print("  => ALL components solvable exactly with statevector (<=28q)!")
    elif max(sizes) <= 32:
        print("  => Largest component solvable on LUMI (<=32q)")
    else:
        print(f"  => Largest component ({max(sizes)}q) NOT directly solvable")
    print()
