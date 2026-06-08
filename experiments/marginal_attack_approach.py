from qiskit import QuantumCircuit, transpile
from qiskit_aer import AerSimulator
from qiskit_aer.primitives import Estimator
from qiskit.quantum_info import SparsePauliOp
import numpy as np
import time

# 1) Load circuit
qasm_path = "circuits/challenge-24_29.qasm"
qc = QuantumCircuit.from_qasm_file(qasm_path)
qc_no_meas = qc.remove_final_measurements(inplace=False)

print(f"Number of qubits:   {qc.num_qubits}")
print(f"Gate counts:        {qc.count_ops()}")

n = qc_no_meas.num_qubits

# 2) Build single-qubit Z observables using SparsePauliOp
#    Qiskit uses little-endian: qubit i maps to position i in the Pauli string
Z_ops = []
for i in range(n):
    pauli_str = ''.join('Z' if j == i else 'I' for j in range(n))
    Z_ops.append(SparsePauliOp(pauli_str))

# 3) Run Estimator to get <Z_i> for each qubit
estimator = Estimator(
    backend_options={"method": "matrix_product_state",
                     "matrix_product_state_max_bond_dimension": 64},
    run_options={"shots": 2048}
)

start_time = time.time()

z_expvals = []
for i, Z_op in enumerate(Z_ops):
    job = estimator.run([qc_no_meas], [Z_op])
    exp_val = job.result().values[0]
    z_expvals.append(exp_val)
    print(f"qubit {i:2d}:  <Z_{i}> = {exp_val:.6f}")

end_time = time.time()
print(f"\nTotal time: {end_time - start_time:.2f} seconds")

# 4) Reconstruct bitstring
#    <Z_i> < 0  =>  qubit i favors |1>
#    <Z_i> > 0  =>  qubit i favors |0>
z_expvals = np.array(z_expvals)
bits = (z_expvals < 0).astype(int)

# 5) Build peak bitstring
# Qiskit convention: rightmost bit = qubit 0
# So we reverse the bits array to get the standard bitstring ordering
peak_bitstring = ''.join(str(b) for b in bits[::-1])

print(f"\nPredicted peak bitstring: {peak_bitstring}")