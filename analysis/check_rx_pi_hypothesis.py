"""
Test hypothesis: the target bitstring = qubits with net RX(pi) in circuit.
For small circuits we have exact statevector answers to validate against.
"""
import math
import numpy as np
from qiskit import QuantumCircuit
from collections import defaultdict

# Exact answers from statevector for small circuits
EXACT = {
    "circuits/challenge-8_1.qasm":  "10101101",
    "circuits/challenge-8_11.qasm": "01001110",
    "circuits/challenge-8_27.qasm": "11001001",
    "circuits/challenge-16_12.qasm": "1111000101101011",
    "circuits/challenge-16_28.qasm": "1101001111011100",
    "circuits/challenge-24_13.qasm": "111110011111001011010001",
    "circuits/challenge-24_29.qasm": "110100010111100001001001",
    "circuits/challenge-24_3.qasm":  "011110010000101010001000",
}

def rx_pi_bitstring(qasm_path):
    """Find all RX(pi) gates and compute net effect per qubit (mod 2)."""
    qc = QuantumCircuit.from_qasm_file(qasm_path)
    n = qc.num_qubits
    # Count RX(pi) hits per qubit (mod 2): odd → qubit is |1⟩
    flip = defaultdict(int)
    for inst in qc.data:
        if inst.operation.name == 'rx':
            angle = float(inst.operation.params[0])
            if abs(abs(angle) - math.pi) < 1e-4:
                q = qc.find_bit(inst.qubits[0]).index
                flip[q] += 1
    # In Qiskit bitstring order: highest qubit first
    bits = ["1" if flip.get(q, 0) % 2 == 1 else "0" for q in range(n-1, -1, -1)]
    return "".join(bits), dict(flip)

print("=== RX(pi) hypothesis vs exact statevector answers ===\n")
for path, exact in EXACT.items():
    pred, flips = rx_pi_bitstring(path)
    # Count mismatches with exact
    diff = sum(a != b for a, b in zip(pred, exact))
    pi_qubits = [q for q, cnt in sorted(flips.items()) if cnt % 2 == 1]
    print(f"{path.split('/')[-1]}:")
    print(f"  Exact:      {exact}")
    print(f"  RX(pi) hyp: {pred}  ({diff} bit differences)")
    print(f"  RX(pi) gates on qubits: {pi_qubits}")
    print()

# Also check the 40-qubit circuit
path40 = "circuits/challenge-40_35.qasm"
pred40, flips40 = rx_pi_bitstring(path40)
pi_qubits40 = [q for q, cnt in sorted(flips40.items()) if cnt % 2 == 1]
print(f"\n=== 40-qubit circuit ===")
print(f"  RX(pi) qubit hypothesis: {pred40}")
print(f"  Qubits with net RX(pi): {pi_qubits40}")
print(f"  (No exact answer to compare against)")
