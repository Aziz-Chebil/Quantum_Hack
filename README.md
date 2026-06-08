# quantum_hack, Finland 2026

CTF/hackathon challenge: find the **peak bitstring** (highest-probability measurement outcome) for a set of obfuscated quantum circuits stored as OpenQASM 2.0 files.

---

## Challenge structure

Each circuit has the hidden mathematical form:

```
C = U₁ U₁† · P₁ · U₂ U₂† · P₂ · U₃ U₃†
```

Since each `Uᵢ Uᵢ†= I`, the effective operation is just `P₁ · P₂` — a layer of `RX(π/0)` gates that flips specific qubits from `|0⟩` to `|1⟩`, encoding the target bitstring. An obfuscation engine hides this by commuting single-qubit gates across CX gates between sections.

---

## Folder layout

```
quantum_hack/
├── solve_circuit.py          # Primary solver — run this
├── solve_all.py              # Batch solver for all circuits
├── requirements.txt
│
├── circuits/                 # 13 challenge QASM files (8–64 qubits)
│
├── analysis/                 # Diagnostic tools
│   ├── analyze_40.py             # Gate/angle breakdown for 40-qubit circuit
│   ├── analyze_connectivity.py   # CX graph partitioning for all circuits
│   ├── check_rx_pi_hypothesis.py # Test RX(π)-qubit hypothesis vs exact answers
│   └── try_pyzx.py               # PyZX full_reduce experiment
│
├── experiments/              # Historical approaches (kept for reference)
│   ├── P01_easy.py               # First attempt: Qiskit Statevector
│   ├── moderate.py               # MPS for 36-qubit
│   ├── greedy_marginal.py        # Greedy marginal attack (paper §4.3)
│   ├── marginal_attack.py        # SparsePauliOp exact marginals
│   ├── marginal_attack_approach.py
│   ├── peaked_circuit_sim.py     # MPO-based simulator (Kremer & Dupuis 2026)
│   ├── peaked_circuit_unswap.py  # MPO + unswap pass
│   ├── new_method.py             # MPO/unswap via quimb
│   ├── new_new_method.py         # Middle-MPO attack
│   ├── solve_circuit_tnbp.py     # Tensor network + belief propagation
│   ├── tno_method.py             # TNO contraction
│   ├── solve_by_factoring.py     # CX-graph factoring into subsystems
│   ├── solve_hybrid_pyzx_approx.py
│   ├── cloud_solver.py           # BlueQubit cloud execution
│   ├── utils.py                  # Shared quimb/tensor utilities
│   ├── test_peaked_sim.py        # Tests for peaked_circuit_sim.py
│   ├── bricolage.py              # quimb random-circuit sandbox
│   ├── hackquantum_challenge_easy_64_qubits.py
│   ├── check_approx_transpilation.py
│   ├── new_approach_solve_circuit.py
│   ├── new_approach_solve_basics.py
│   ├── new_approach_run_all.py
│   └── new_approach_solve_p4_local.py
│
├── results/                  # JSON solver outputs
│   ├── all_results.json          # Full batch results (method, bitstring, confidence)
│   ├── result.json
│   └── result_8.json
│
├── academic_papers/          # Reference literature
│   ├── 2604.21908v1.pdf          # Kremer & Dupuis — "Efficient Classical Simulation
│   │                             #   of Heuristic Peaked Quantum Circuits" (2026)
│   ├── 2510.25838v1.pdf
│   └── paper.md
│
├── lumi/                     # LUMI HPC job scripts
├── lumi.pub                  # SSH public key for LUMI
└── venv/                     # Python virtual environment
```

---

## Circuits

| File | Qubits | CX gates | Structure | Best method |
|------|--------|----------|-----------|-------------|
| challenge-8_1.qasm | 8 | 15 | 3 components (max 4q) | statevector |
| challenge-8_11.qasm | 8 | 38 | 1 component | statevector |
| challenge-8_27.qasm | 8 | 173 | 1 component | statevector |
| challenge-16_12.qasm | 16 | 137 | 1 component | statevector |
| challenge-16_28.qasm | 16 | 693 | 1 component | statevector |
| challenge-24_13.qasm | 24 | 211 | 2 components (max 23q) | statevector |
| challenge-24_29.qasm | 24 | 1270 | 1 component | statevector |
| challenge-24_3.qasm | 24 | 131 | 3 components (max 22q) | statevector |
| challenge-32_14.qasm | 32 | 333 | 1 component | statevector on LUMI (64 GB RAM) |
| challenge-36_15.qasm | 36 | 393 | 1 component | open |
| challenge-40_35.qasm | 40 | 1193 | 1 component (avg CX degree 19.2) | open |
| challenge-64_10.qasm | 64 | 95 | 34 components (max 13q) | statevector per component |
| challenge-64_26.qasm | 64 | 711 | 1 component | open |

---

## Usage

### Solve a single circuit

```bash
# activate venv first
venv\Scripts\activate

python solve_circuit.py circuits/challenge-8_1.qasm
python solve_circuit.py circuits/challenge-24_29.qasm --shots 8192
python solve_circuit.py circuits/challenge-40_35.qasm --output results/result_40.json
```

### Batch solve all circuits

```bash
# locally (exact statevector for ≤28 qubits, mean-field fallback above that)
python solve_all.py

# on LUMI (enables statevector up to 32 qubits)
python solve_all.py --remote

# results written to results/all_results.json
```

---

## Simulation strategy

| Circuit size | Method | Status |
|---|---|---|
| ≤ 28 qubits | Exact statevector (local) | Correct |
| 29–32 qubits | Exact statevector (LUMI, ≥64 GB RAM) | Correct |
| > 32 qubits | Mean-field approximation | **0% accurate** |

### Why mean-field fails

The mean-field solver assumes `U U†` cancels per qubit (ignoring CX gates). The obfuscation breaks this by commuting single-qubit gates across CX gate boundaries — so the per-qubit contributions from the U blocks no longer cancel cleanly. Validated: 0/8 correct on all exactly-solvable circuits.

### All approaches tried for >32-qubit circuits

| Method | Result |
|---|---|
| MPS (bond_dim 64–256) | ~0.1% peak probability — circuit too entangled |
| Tensor networks (quimb + cotengra) | ~512 GiB intermediate tensors — infeasible |
| Extended stabilizer | Exponential in non-Clifford gate count (~1343) |
| PyZX `full_reduce` | Increases gate count 2950 → 6319; no simplification |
| Qiskit `optimization_level=3` | Removes 0 gates — obfuscation resists cancellation |
| Mean-field | 0% accuracy on all verified circuits |

---

## Installation

```bash
python -m venv venv
venv\Scripts\activate        # Windows
pip install -r requirements.txt
```

---

## LUMI HPC

Job scripts are in `lumi/`. The 32-qubit exact statevector needs ~64 GB RAM — request a full node (128 GB):

```bash
ssh -i lumi.pub <username>@lumi.csc.fi
# then submit job from lumi/ scripts
```

---

## Acknowledgements

- Kremer & Dupuis, *"Efficient Classical Simulation of Heuristic Peaked Quantum Circuits"* (arXiv:2604.21908, 2026) — the key reference for the MPO middle-split approach
- [@poig](https://github.com/poig) — insight that PyZX can simplify circuits before MPS sampling
- [@nadakhatab](https://github.com/nadakhatab) — collaboration on simplification techniques
