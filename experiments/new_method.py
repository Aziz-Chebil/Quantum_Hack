from utils import to_backend_cuda
from unswap import mpo_compress_unswap, mpo_to_mps
from qiskit import QuantumCircuit
import time
from qiskit.transpiler.passes import Collect2qBlocks, ConsolidateBlocks
from qiskit.transpiler import PassManager

collect_2q = PassManager([Collect2qBlocks(), ConsolidateBlocks(force_consolidate=True)])
t0 = time.perf_counter()
circuit = QuantumCircuit.from_qasm_file("challenge-40_35.qasm")
circuit = collect_2q.run(circuit)
circuit.count_ops()

mpo, layers_left, layers_right, stats_data = mpo_compress_unswap(
    circuit, seed=123, 
    to_backend=to_backend_cuda, cutoff=0.002, max_bond=8192,  # MPO options
    unswap_threshold=1e6, center_ratio=0.5, equal=False, flip_freq=None, max_its=20, early_stopping_gates=0, hows=("both", "left", "right"), # unswapping options
)

mps, perm = mpo_to_mps(mpo, layers_left[:-2], layers_right, cutoff=0.002, to_backend=to_backend_cuda)

raw_samples = [p for p,_ in list(mps.sample(1000))]
samples = ["".join(str(b) for b in bs) for bs in raw_samples]

from collections import Counter
csamples = Counter(samples)

pred_bs = csamples.most_common()[0][0]
perm_pred_bs = "".join([pred_bs[i] for i in perm])
perm_most_common = [("".join([bss[i] for i in perm]), cc) for bss, cc in csamples.most_common()[:20]]
perm_most_common

print(perm_pred_bs)
total_time = time.perf_counter() - t0
print(f"Total time: {total_time:.2f}s")