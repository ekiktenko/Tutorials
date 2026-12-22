import unittest

import numpy as np
from numpy.testing import assert_allclose

from quantum_physics import qutils as q


class QuantumUtilities(unittest.TestCase):
    def test_noncommuting_states(self):
        zero = np.array([1, 0])
        plus = q.PSI_PLUS
        for a in [zero, np.outer(zero, zero)]:
            for b in [plus, np.outer(plus, plus)]:
                self.assertAlmostEqual(q.fidelity(a, b), 0.5)

    def test_mixed_qubits(self):
        a = (q.SIGMA[0] + 0.6 * q.SIGMA[1]) / 2
        b = (q.SIGMA[0] + 0.8 * q.SIGMA[2]) / 2
        expected = np.trace(a @ b) + 2 * np.sqrt(np.linalg.det(a) * np.linalg.det(b))
        self.assertAlmostEqual(q.fidelity(a, b), expected.real)

    def test_entangled_pairs(self):
        for d in (2, 3):
            psi = np.eye(d).ravel() / np.sqrt(d)
            for state in [psi, np.outer(psi, psi)]:
                reduced = q.get_reduced_densmatr(state, [0], 2, dim=d)
                assert_allclose(reduced, np.eye(d) / d)
                self.assertAlmostEqual(q.mutinfo(state, 0, 1, 2, dim=d), 2)

    def test_product_and_thermal_states(self):
        state = np.kron(q.PSI_PLUS, q.PSI_MINUS)
        assert_allclose(q.get_mutinfo_matrix(state, 2), 0, atol=1e-12)
        self.assertAlmostEqual(q.vnentropy(q.rho_thermal(q.SIGMA[3], 0)), 1)

    def test_pauli_placement(self):
        assert_allclose(q.put_paulis_on_pos([2, 1], [1, 0], 2),
                        np.kron(q.SIGMA[1], q.SIGMA[2]))
        assert_allclose(q.anticom(q.SIGMA[1], q.SIGMA[3]), 0)
