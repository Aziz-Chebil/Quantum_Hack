"""Analyze the structure of challenge-40_35.qasm to find the U-block boundaries."""
import math
import numpy as np
from qiskit import QuantumCircuit
from collections import Counter

qc = QuantumCircuit.from_qasm_file("circuits/challenge-40_35.qasm")
n = qc.num_qubits
gates = list(qc.data)

print(f"=== challenge-40_35.qasm: {n}q, {len(gates)} gates, depth={qc.depth()} ===\n")

# Gate type counts
names = [g.operation.name for g in gates]
print("Gate counts:", dict(Counter(names)))

# Angle histogram for rx and rz gates
rx_angles = [float(g.operation.params[0]) % (2*math.pi) for g in gates if g.operation.name == 'rx']
rz_angles = [float(g.operation.params[0]) % (2*math.pi) for g in gates if g.operation.name == 'rz']

SPECIAL = {0.0: 'I', math.pi: 'X', math.pi/2: 'Y/2', 3*math.pi/2: '-Y/2',
           math.pi/4: 'T', 3*math.pi/4: 'S+T', math.pi*3/2: 'Z'}

def classify_angle(a, tol=1e-4):
    for ref, name in SPECIAL.items():
        if abs((a % (2*math.pi)) - ref) < tol or abs((a % (2*math.pi)) - ref - 2*math.pi) < tol:
            return name
    return f"{a:.4f}"

# RX angles: pi=X gate, 0=identity — these are the P-layer gates we care about
rx_classified = Counter(classify_angle(a) for a in rx_angles)
print("\nRX angle classes:", dict(rx_classified))
print(f"  RX(pi) count = {rx_classified.get('X', 0)}  <- potential P-layer X gates")
print(f"  RX(0)  count = {rx_classified.get('I', 0)}  <- potential P-layer I gates")

rz_classified = Counter(classify_angle(a) for a in rz_angles)
print("\nRZ angle classes:", dict(rz_classified))

# Find all RX(pi) positions and which qubits they act on
print("\n--- RX(pi) gate positions ---")
pi_gates = []
for i, g in enumerate(gates):
    if g.operation.name == 'rx':
        angle = float(g.operation.params[0])
        if abs(abs(angle) - math.pi) < 1e-4:
            q = qc.find_bit(g.qubits[0]).index
            pi_gates.append((i, q, angle))

print(f"Total RX(pi) gates: {len(pi_gates)}")
for idx, q, a in pi_gates:
    print(f"  gate[{idx}] on q{q}, angle={a:.4f}")

# Look at circuit layers: are all 2q gates (cx/swap) clustered?
print("\n--- CX/SWAP gate distribution by position ---")
cx_positions = [i for i, g in enumerate(gates) if g.operation.name in ('cx', 'swap')]
print(f"CX/SWAP count: {len(cx_positions)}")
print(f"First 20 CX positions: {cx_positions[:20]}")
print(f"Last 20 CX positions: {cx_positions[-20:]}")

# Check for "inverse" patterns: if G at position i, is G† at a later position?
# For RX(theta): RX(-theta) is the inverse
print("\n--- Looking for gate-inverse pairs (RX/RZ cancellations) ---")
sq_gates = [(i, g.operation.name, float(g.operation.params[0]), qc.find_bit(g.qubits[0]).index)
            for i, g in enumerate(gates)
            if g.operation.name in ('rx', 'rz') and len(g.qubits) == 1]

# For each rx(a) on qubit q, look for rx(-a) on same qubit later
cancel_pairs = []
for j, (i, name, angle, q) in enumerate(sq_gates):
    for k, (i2, name2, angle2, q2) in enumerate(sq_gates[j+1:], j+1):
        if name2 == name and q2 == q and abs(angle + angle2) < 1e-4 or abs(abs(angle + angle2) - 2*math.pi) < 1e-4:
            cancel_pairs.append((i, i2, name, q, angle))
            break

print(f"Found {len(cancel_pairs)} potential gate-inverse pairs")
print(f"First 10: {cancel_pairs[:10]}")
