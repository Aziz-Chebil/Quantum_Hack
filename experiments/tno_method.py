from utils import contract_core, tno_to_tne, extract_bitstring, iter_layers
from qiskit import QuantumCircuit
import pandas as pd
import time
circuit = QuantumCircuit.from_qasm_file("circuits/challenge-8_1.qasm")
circuit_layers = list(iter_layers(circuit))
tno, stats = contract_core(circuit_layers, chunk_size=2, cutoff=0.01, max_bond=16, to_backend=None)
tne = tno_to_tne(tno, max_bond=8, cutoff=0.01, to_backend=None)
pred_bitstring, qubit_marginals = extract_bitstring(tne)
print(pred_bitstring[::-1])