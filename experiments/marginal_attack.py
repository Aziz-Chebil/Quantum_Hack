from qiskit import QuantumCircuit
from qiskit.quantum_info import Statevector, SparsePauliOp
from qiskit_aer import AerSimulator
import numpy as np
import sys


def build_z_pauli(n, q):
    label = ["I"] * n
    label[n - 1 - q] = "Z"
    return SparsePauliOp.from_list([("".join(label), 1.0)])


def exact_marginals(qc):

    psi = Statevector.from_instruction(qc)

    zvals = []

    for q in range(qc.num_qubits):

        obs = build_z_pauli(qc.num_qubits, q)

        val = np.real(
            psi.expectation_value(obs)
        )

        zvals.append(val)

    return np.array(zvals)


def mps_marginals(qc):

    backend = AerSimulator(
        method="matrix_product_state"
    )

    tqc = qc.copy()
    tqc.save_matrix_product_state()

    result = backend.run(tqc).result()

    try:
        mps = result.data(0)["matrix_product_state"]
    except Exception:
        raise RuntimeError(
            "Current Aer version does not expose "
            "matrix_product_state. "
            "Try exact statevector or upgrade Aer."
        )

    raise NotImplementedError(
        "Aer exposes the MPS but not direct "
        "expectation-value APIs. "
        "Use exact mode for <=25 qubits "
        "or switch to quimb."
    )


def bitstring_from_z(zvals):

    bits = []

    for z in zvals:

        if z > 0:
            bits.append("0")
        else:
            bits.append("1")

    return "".join(bits)


def confidence_report(zvals):

    print("\nPer-qubit marginals:")
    print()

    for i, z in enumerate(zvals):

        p0 = (1 + z) / 2
        p1 = 1 - p0

        print(
            f"q{i:02d}: "
            f"<Z>={z:+.4f} "
            f"P(0)={p0:.4f} "
            f"P(1)={p1:.4f}"
        )


def solve(qasm):

    qc = QuantumCircuit.from_qasm_file(qasm)

    print()
    print("qubits :", qc.num_qubits)
    print("depth  :", qc.depth())
    print("gates  :", qc.size())

    if qc.num_qubits <= 25:

        print("\nUsing exact statevector")

        zvals = exact_marginals(qc)

    else:

        print(
            "\nCircuit too large for exact "
            "statevector."
        )
        print(
            "Need a quimb-based MPS backend "
            "for marginal estimation."
        )
        return

    candidate = bitstring_from_z(zvals)

    confidence_report(zvals)

    print()
    print("Candidate bitstring:")
    print(candidate)

    print()
    print(
        "Mean |<Z>| =",
        np.mean(np.abs(zvals))
    )


if __name__ == "__main__":

    solve(sys.argv[1])