import numpy as np
import quimb as qu
import quimb.tensor as qtn


# --------------------------------------------------
# random test circuit
# --------------------------------------------------

def build_random_circuit(n=20, depth=20):

    circ = qtn.Circuit(n)

    for d in range(depth):

        for q in range(n):
            circ.apply_gate(
                'RX',
                np.random.uniform(0, 2*np.pi),
                q
            )

        for q in range(n - 1):

            circ.apply_gate(
                'RZZ',
                np.random.uniform(0, 2*np.pi),
                q,
                q + 1
            )

    return circ


# --------------------------------------------------
# split circuit in half
# --------------------------------------------------

def split_circuit(circ):

    ops = list(circ.data)

    mid = len(ops) // 2

    left = ops[:mid]
    right = ops[mid:]
    return left, right


# --------------------------------------------------
# identity MPO
# --------------------------------------------------

def identity_mpo(n):

    return qtn.MPO_identity(n)


# --------------------------------------------------
# gate -> MPO
# --------------------------------------------------

def gate_to_mpo(gate, n):

    c = qtn.Circuit(n)

    c.apply_gate(
        gate.label,
        *gate.params,
        *gate.qubits
    )

    return c.uni.to_mpo()


# --------------------------------------------------
# absorb one gate
# --------------------------------------------------

def absorb_gate(mpo, gate, n, max_bond):

    g_mpo = gate_to_mpo(gate, n)

    mpo = mpo.apply(g_mpo)

    mpo.compress(
        max_bond=max_bond,
        cutoff=1e-10
    )

    return mpo


# --------------------------------------------------
# middle contraction
# --------------------------------------------------

def middle_contract(
    left,
    right,
    n,
    max_bond=256
):

    mpo = identity_mpo(n)

    l = len(left) - 1
    r = 0

    while l >= 0 or r < len(right):

        if l >= 0:
            mpo = absorb_gate(
                mpo,
                left[l],
                n,
                max_bond
            )
            l -= 1

        if r < len(right):
            mpo = absorb_gate(
                mpo,
                right[r],
                n,
                max_bond
            )
            r += 1

    return mpo


# --------------------------------------------------
# mpo -> mps
# --------------------------------------------------

def mpo_to_state(mpo):

    psi0 = qtn.MPS_computational_state(
        '0' * mpo.nsites
    )

    psi = mpo.apply(psi0)

    psi.compress()

    return psi


# --------------------------------------------------
# sample
# --------------------------------------------------

def sample_mps(psi, shots=100):

    samples = []

    for _ in range(shots):

        s = psi.sample()

        samples.append(s)

    return samples


# --------------------------------------------------
# main
# --------------------------------------------------
from qiskit import QuantumCircuit

if __name__ == "__main__":

    N = 20
    DEPTH = 20

    circ = circuit = QuantumCircuit.from_qasm_file("circuits/challenge-8_1.qasm")
    print(type(circ))
    print(len(circ.data))

    left, right = split_circuit(circ)

    mpo = middle_contract(
        left,
        right,
        N,
        max_bond=256
    )

    psi = mpo_to_state(mpo)

    print("max bond:")
    print(max(psi.bond_sizes()))

    samples = sample_mps(
        psi,
        shots=20
    )

    print("\nSamples:")
    for s in samples:
        print(s)