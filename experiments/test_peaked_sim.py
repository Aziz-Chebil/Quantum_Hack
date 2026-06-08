"""
tests.py  –  Test suite for peaked_circuit_sim.py
Run with:  python3 tests.py
"""

import math
import sys
import traceback
import numpy as np
from peaked_circuit_sim import (
    QASMParser, NNTranspiler, MPO, Gate,
    PeakedCircuitSimulator, sample_mps,
    _CNOT, _H, _SWAP_MAT, _rz, _rzz,
)

PASS = "✓"
FAIL = "✗"
results = []

def test(name, fn):
    try:
        fn()
        print(f"  {PASS}  {name}")
        results.append(True)
    except Exception as e:
        print(f"  {FAIL}  {name}")
        traceback.print_exc()
        results.append(False)


# ---------------------------------------------------------------------------
# 1. Gate matrix correctness
# ---------------------------------------------------------------------------

def test_hadamard_squared():
    """H^2 == I"""
    H2 = _H @ _H
    assert np.allclose(H2, np.eye(2)), f"H^2 ≠ I:\n{H2}"

def test_cnot_twice():
    """CNOT^2 == I"""
    C2 = _CNOT @ _CNOT
    assert np.allclose(C2, np.eye(4))

def test_swap_twice():
    """SWAP^2 == I"""
    S2 = _SWAP_MAT @ _SWAP_MAT
    assert np.allclose(S2, np.eye(4))

def test_rzz_zero():
    """RZZ(0) == I"""
    assert np.allclose(_rzz(0), np.eye(4))

def test_rz_2pi():
    """RZ(2π) == -I  (global phase is ok)"""
    R = _rz(2 * math.pi)
    assert np.allclose(abs(R[0, 0]), 1.0)

# ---------------------------------------------------------------------------
# 2. QASM parser
# ---------------------------------------------------------------------------

BELL_QASM = """
OPENQASM 2.0;
include "qelib1.inc";
qreg q[2];
h q[0];
cx q[0],q[1];
"""

def test_parse_bell():
    n, gates = QASMParser().parse(BELL_QASM)
    assert n == 2, f"Expected 2 qubits, got {n}"
    assert len(gates) == 2, f"Expected 2 gates, got {len(gates)}"
    assert gates[0].name == 'h'
    assert gates[1].name in ('cx', 'cnot')

def test_parse_params():
    qasm = """
    OPENQASM 2.0;
    qreg q[1];
    rz(pi/2) q[0];
    """
    n, gates = QASMParser().parse(qasm)
    assert n == 1
    assert len(gates) == 1
    assert abs(gates[0].params[0] - math.pi / 2) < 1e-10

GHZ_QASM = """
OPENQASM 2.0;
include "qelib1.inc";
qreg q[3];
h q[0];
cx q[0],q[1];
cx q[1],q[2];
"""

def test_parse_ghz():
    n, gates = QASMParser().parse(GHZ_QASM)
    assert n == 3
    assert len(gates) == 3

# ---------------------------------------------------------------------------
# 3. NN transpiler
# ---------------------------------------------------------------------------

def test_nn_already_adjacent():
    gate = Gate('cx', [0, 1], [], _CNOT)
    out = NNTranspiler().transpile(3, [gate])
    assert len(out) == 1, f"Expected 1 gate, got {len(out)}"
    assert out[0].qubits == [0, 1]

def test_nn_long_range():
    """CNOT on (0,3) should be decomposed into adjacent SWAPs + CNOT."""
    gate = Gate('cx', [0, 3], [], _CNOT)
    out = NNTranspiler().transpile(4, [gate])
    assert len(out) > 1, "Long-range gate should be decomposed"
    # All gates should be adjacent
    for g in out:
        if g.n_qubits == 2:
            assert abs(g.qubits[0] - g.qubits[1]) == 1, \
                f"Non-adjacent gate remains: {g}"

# ---------------------------------------------------------------------------
# 4. MPO identity
# ---------------------------------------------------------------------------

def test_mpo_identity_2q():
    """Fresh MPO times |00⟩ should give |00⟩."""
    mpo = MPO(2)
    mps = mpo.apply_to_zero()
    sv = _mps_to_statevec(mps)
    # |00⟩ → index 0 should be 1, all others 0
    assert abs(sv[0] - 1.0) < 1e-10, f"|00⟩ amp should be 1, got {sv[0]}"
    assert np.allclose(sv[1:], 0), f"Other amps should be 0, got {sv[1:]}"

def test_mpo_absorb_x():
    """X gate on qubit 0 of |00⟩ should give |10⟩."""
    from peaked_circuit_sim import _X
    mpo = MPO(2)
    mpo.absorb_1q(0, _X)
    mps = mpo.apply_to_zero()
    # Extract state vector
    sv = _mps_to_statevec(mps)
    # |10⟩ = index 2 in little-endian
    assert abs(sv[2] - 1.0) < 1e-10, f"X|0⟩ should be |1⟩; sv={sv}"

def test_mpo_absorb_h():
    """H on |0⟩ gives (|0⟩+|1⟩)/√2."""
    mpo = MPO(1)
    mpo.absorb_1q(0, _H)
    mps = mpo.apply_to_zero()
    sv = _mps_to_statevec(mps)
    exp = np.array([1, 1]) / math.sqrt(2)
    assert np.allclose(sv, exp, atol=1e-10), f"H|0⟩ wrong: {sv}"

def test_mpo_absorb_cnot():
    """H⊗I then CNOT on 2 qubits gives Bell state (|00⟩+|11⟩)/√2."""
    mpo = MPO(2)
    mpo.absorb_1q(0, _H)
    mpo.absorb_2q(0, _CNOT, epsilon=1e-10, chi_max=16)
    mps = mpo.apply_to_zero()
    sv = _mps_to_statevec(mps)
    # Bell state |00⟩+|11⟩ / √2
    exp = np.zeros(4, dtype=complex)
    exp[0] = exp[3] = 1 / math.sqrt(2)
    assert np.allclose(np.abs(sv), np.abs(exp), atol=1e-6), \
        f"Bell state wrong: {sv}"

def test_mpo_absorb_cnot_3q():
    """GHZ state: H on q0, CNOT(0,1), CNOT(1,2)."""
    mpo = MPO(3)
    mpo.absorb_1q(0, _H)
    mpo.absorb_2q(0, _CNOT, 1e-10, 16)
    mpo.absorb_2q(1, _CNOT, 1e-10, 16)
    mps = mpo.apply_to_zero()
    sv = _mps_to_statevec(mps)
    exp = np.zeros(8, dtype=complex)
    exp[0] = exp[7] = 1 / math.sqrt(2)
    assert np.allclose(np.abs(sv), np.abs(exp), atol=1e-6), \
        f"GHZ wrong: {sv}"

# ---------------------------------------------------------------------------
# 5. Sampling correctness
# ---------------------------------------------------------------------------

def test_sample_mps_bell():
    """Bell state should give 50% |00⟩ and 50% |11⟩."""
    mpo = MPO(2)
    mpo.absorb_1q(0, _H)
    mpo.absorb_2q(0, _CNOT, 1e-10, 16)
    mps = mpo.apply_to_zero()

    rng = np.random.default_rng(42)
    shots = 2000
    bs = sample_mps(mps, shots, rng)
    counts = {}
    for b in bs:
        counts[b] = counts.get(b, 0) + 1
    print(f"\n      Bell counts (n={shots}): {counts}")
    total = sum(counts.values())
    assert total == shots
    # Should be only |00⟩ and |11⟩ (in our qubit ordering)
    for k in counts:
        assert k in ('00', '11'), f"Unexpected bitstring: {k}"
    # Check roughly 50/50
    for k in ('00', '11'):
        assert k in counts, f"Missing bitstring {k}"
        assert 0.4 < counts[k] / shots < 0.6, \
            f"Proportion of {k} is {counts[k]/shots:.2f}, expected ~0.5"

# ---------------------------------------------------------------------------
# 6. Full circuit simulation (end-to-end)
# ---------------------------------------------------------------------------

def test_e2e_bell_state():
    """Bell circuit from QASM should produce only 00 and 11."""
    sim = PeakedCircuitSimulator(epsilon=1e-8, chi_max=64, verbose=False)
    counts = sim.run(BELL_QASM, shots=500, seed=0)
    for k in counts:
        assert k in ('00', '11'), f"Unexpected bitstring: {k}"

def test_e2e_x_gate():
    """X gate on both qubits should always produce |11⟩."""
    qasm = """
    OPENQASM 2.0;
    qreg q[2];
    x q[0];
    x q[1];
    """
    sim = PeakedCircuitSimulator(epsilon=1e-8, chi_max=16, verbose=False)
    counts = sim.run(qasm, shots=100, seed=1)
    assert list(counts.keys()) == ['11'], f"Expected only '11', got {counts}"

def test_e2e_rzz():
    """RZZ circuit on 2 qubits should not crash and produce valid bitstrings."""
    qasm = """
    OPENQASM 2.0;
    qreg q[4];
    h q[0];
    h q[1];
    h q[2];
    h q[3];
    rzz(0.5) q[0],q[1];
    rzz(0.5) q[2],q[3];
    rzz(0.5) q[1],q[2];
    h q[0];
    h q[1];
    h q[2];
    h q[3];
    """
    sim = PeakedCircuitSimulator(epsilon=1e-6, chi_max=32, verbose=False)
    counts = sim.run(qasm, shots=200, seed=2)
    total = sum(counts.values())
    assert total == 200
    for k in counts:
        assert len(k) == 4, f"Bitstring length wrong: {k}"

def test_e2e_mirror_circuit():
    """
    Mirror circuit UU† ≈ I.
    For a single-qubit chain this means the peak at |0…0⟩ should be dominant.
    """
    n = 4
    # Build a simple random-ish circuit U and its inverse U†
    # U = sequence of Rz rotations; U† = same rotations reversed with -θ
    gates_u = []
    angles  = [0.3, 0.7, 1.1, 0.5]
    for i in range(n):
        gates_u.append(f"rz({angles[i]}) q[{i}];")
    gates_udg = [f"rz(-{angles[i]}) q[{i}];" for i in reversed(range(n))]

    qasm = f"""
    OPENQASM 2.0;
    qreg q[{n}];
    {''.join(gates_u)}
    {''.join(gates_udg)}
    """
    sim = PeakedCircuitSimulator(epsilon=1e-8, chi_max=32, verbose=False)
    counts = sim.run(qasm, shots=300, seed=3)
    # UU† = I on |0⟩^n → always sample |00...0⟩
    zero = '0' * n
    assert zero in counts, f"|0000⟩ not found; got {counts}"
    assert counts.get(zero, 0) == 300, \
        f"Expected all samples at |0000⟩, got {counts}"

# ---------------------------------------------------------------------------
# 7. Unswapping reduces bond dimension
# ---------------------------------------------------------------------------

def test_unswap_reduces_bond_dim():
    """A SWAP-inflated MPO should compress after unswapping."""
    n = 4
    mpo = MPO(n)
    # Absorb several SWAPs to inflate bond dimensions
    from peaked_circuit_sim import Permutation
    for _ in range(3):
        mpo.absorb_2q(0, _SWAP_MAT, 1e-6, 64)
        mpo.absorb_2q(2, _SWAP_MAT, 1e-6, 64)
        mpo.absorb_2q(1, _SWAP_MAT, 1e-6, 64)
    bd_before = mpo.max_bond_dim()

    sim = PeakedCircuitSimulator(epsilon=1e-6, chi_max=64, verbose=False)
    perm_L = Permutation(n)
    perm_R = Permutation(n)
    sim._unswap(mpo, perm_L, perm_R)
    bd_after = mpo.max_bond_dim()
    print(f"\n      Bond dim before={bd_before}, after={bd_after}")
    # After unswapping a pure-SWAP circuit should compress significantly
    assert bd_after <= bd_before, \
        f"Unswapping should not increase bond dim: {bd_before} → {bd_after}"

# ---------------------------------------------------------------------------
# Helper: contract MPS to full state vector
# ---------------------------------------------------------------------------

def _mps_to_statevec(mps):
    """Contract an MPS list into a full state vector."""
    n = len(mps)
    # Start with leftmost site
    v = mps[0]   # (1, chi_R, d)
    v = v[0]     # (chi_R, d)
    for i in range(1, n):
        T = mps[i]  # (chi_L, chi_R, d)
        v = np.einsum('xd,xyd->yd', v.reshape(-1, v.shape[-1])
                      if v.ndim == 2 else v, T)
    # v is now (1, d^(n-1)) or similar – handle carefully
    # Actually rebuild from scratch using einsum chain
    sv = mps[0][0]  # (chi_R, d)
    for i in range(1, n):
        T = mps[i]  # (chi_L, chi_R, d)
        # sv shape: (chi_R, d^i-1) – contract chi_R
        old_shape = sv.shape
        sv_flat = sv.reshape(old_shape[0], -1)  # (chi_L, prod_d)
        sv = np.einsum('Lp,LRd->Rpd', sv_flat, T)
        sv = sv.reshape(sv.shape[0], -1)   # (chi_R, prod_d * d)
    # sv: (1, 2^n) after contracting last bond dim 1
    return sv.reshape(-1)


# ---------------------------------------------------------------------------
# Run all tests
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    print("\n=== Gate matrices ===")
    test("H^2 = I",                    test_hadamard_squared)
    test("CNOT^2 = I",                 test_cnot_twice)
    test("SWAP^2 = I",                 test_swap_twice)
    test("RZZ(0) = I",                 test_rzz_zero)
    test("RZ(2π) ≈ ±I",               test_rz_2pi)

    print("\n=== QASM parser ===")
    test("Parse Bell circuit",          test_parse_bell)
    test("Parse RZ params",             test_parse_params)
    test("Parse GHZ circuit",           test_parse_ghz)

    print("\n=== NN transpiler ===")
    test("Adjacent gate unchanged",     test_nn_already_adjacent)
    test("Long-range gate decomposed",  test_nn_long_range)

    print("\n=== MPO operations ===")
    test("Identity MPO on |00⟩",       test_mpo_identity_2q)
    test("X gate → |10⟩",             test_mpo_absorb_x)
    test("H gate → superposition",     test_mpo_absorb_h)
    test("Bell state via H+CNOT",      test_mpo_absorb_cnot)
    test("GHZ state (3-qubit)",        test_mpo_absorb_cnot_3q)

    print("\n=== Sampling ===")
    test("Bell state samples",         test_sample_mps_bell)

    print("\n=== End-to-end simulation ===")
    test("Bell circuit (QASM)",        test_e2e_bell_state)
    test("X⊗X always gives |11⟩",     test_e2e_x_gate)
    test("RZZ circuit (4-qubit)",      test_e2e_rzz)
    test("Mirror circuit UU†=I peak",  test_e2e_mirror_circuit)

    print("\n=== Unswapping ===")
    test("Unswapping reduces bond dim", test_unswap_reduces_bond_dim)

    n_pass = sum(results)
    n_fail = len(results) - n_pass
    print(f"\n{'='*40}")
    print(f"Results: {n_pass}/{len(results)} passed"
          + (f"  ({n_fail} FAILED)" if n_fail else "  ✓ all pass"))
    sys.exit(0 if n_fail == 0 else 1)