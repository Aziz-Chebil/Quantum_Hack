from qiskit import QuantumCircuit, transpile
from qiskit_aer import AerSimulator

# 1) Load QASM circuit
qasm_path = "circuits/challenge-36_15.qasm"
qc = QuantumCircuit.from_qasm_file(qasm_path)

# 2) Ensure we have measurements for shot-based sampling
qc.measure_all()

# 3) Configure MPS simulator
shots = 4096
bond_dim = 128  # try 32, 64, 128, ... (higher is usually more accurate)

sim = AerSimulator(
  method="matrix_product_state",
  matrix_product_state_max_bond_dimension=bond_dim,
)

# 4) Transpile + run
result = sim.run(qc, shots=shots).result()
counts = result.get_counts()

# 5) Most frequent bitstring as peak estimate
peak_bitstring = max(counts, key=counts.get)
peak_count = counts[peak_bitstring]
peak_prob_est = peak_count / shots

print("Estimated peak bitstring:", peak_bitstring)
print("Estimated peak probability:", peak_prob_est)
