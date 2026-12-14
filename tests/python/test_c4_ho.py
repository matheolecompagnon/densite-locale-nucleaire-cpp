#!/usr/bin/env python3
"""!
@file test_c4_ho.py
@author à compléter (responsable de la tâche C4)
@brief Tests unitaires de python/jmmm/c4_ho.py (représentation HO : Tr(X rho)).
@details Lancement depuis la racine du dépôt : python3 tests/python/test_c4_ho.py
@date 2026-12-02
@copyright Copyright (c) 2026
"""
import os
import sys
import unittest

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "python"))

from jmmm import c4_ho as ho  # noqa: E402
from jmmm import o1_nucleus as nucleus  # noqa: E402
from jmmm import c2_newton_cotes as newton_cotes  # noqa: E402
from jmmm import e2_exact_quadrature as exact_quadrature  # noqa: E402


class TestHoBasis(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        os.chdir(ROOT)
        cls.basis = nucleus.load_basis()

    def test_n_states(self):
        """la base du sujet contient 374 états"""
        self.assertEqual(ho.n_states(self.basis), 374)

    def test_index_triplet_roundtrip(self):
        """index_to_triplet est l'inverse de nucleus.index_to_triplet"""
        for i in range(374):
            self.assertEqual(ho.index_to_triplet(self.basis, i),
                             nucleus.index_to_triplet(self.basis, i))
        with self.assertRaises(IndexError):
            ho.index_to_triplet(self.basis, 374)

    def test_basis_function_shape(self):
        """psi_a sur une grille (rs, zs) : matrice (len(rs), len(zs))"""
        rs = np.linspace(0.0, 5.0, 7)
        zs = np.linspace(-5.0, 5.0, 11)
        psi = ho.basis_function(self.basis, 0, rs, zs)
        self.assertEqual(psi.shape, (7, 11))
        # psi_0 = R(r, 0, 0) x Z(z, 0)
        expected = np.outer(self.basis.rPart(rs, 0, 0), self.basis.zPart(zs, 0))
        np.testing.assert_allclose(psi, expected, rtol=1e-14)


class TestHoKernels(unittest.TestCase):
    def test_shapes_and_values(self):
        """les noyaux X(r, z) * r ont la bonne forme et les bonnes valeurs"""
        xs = np.array([1.0, 2.0, 3.0])
        ys = np.array([-1.0, 0.0, 4.0])
        R, Z = np.meshgrid(xs, ys, indexing="ij")
        for op, expected in (
            ("1", R),
            ("r", R * R),
            ("z", Z * R),
            ("Q20", 0.25 * np.sqrt(5.0 / np.pi) * (2 * Z**2 - R**2) * R),
        ):
            K = ho.operator_kernel(op)(xs, ys)
            self.assertEqual(K.shape, (3, 3))
            np.testing.assert_allclose(K, expected, rtol=1e-14)

    def test_unknown_operator(self):
        with self.assertRaises(ValueError):
            ho.operator_kernel("x")


class TestHoMatrixElements(unittest.TestCase):
    """matrix_element (intégration 2D) comparé à la quadrature exacte (e2)."""

    @classmethod
    def setUpClass(cls):
        os.chdir(ROOT)
        cls.basis = nucleus.load_basis()
        cls.rs = np.linspace(0.0, 15.0, 101)
        cls.zs = np.linspace(-25.0, 25.0, 201)

    def test_overlap_vs_exact(self):
        """op = '1' : S_ab(HO numérique) = S_ab(quadrature exacte)"""
        for a, b in ((0, 0), (0, 1), (50, 50), (373, 373)):
            num = ho.matrix_element(self.basis, a, b, "1", self.rs, self.zs,
                                    newton_cotes.integrate_simpson_2d)
            ex = exact_quadrature.matrix_element_exact(self.basis, a, b, "1", 20)
            self.assertAlmostEqual(num, ex, delta=2e-4,
                                   msg=f"S_{a},{b}: ho={num}, exact={ex}")

    def test_operators_vs_exact(self):
        """op = r, z, Q20 : cohérents avec la quadrature exacte"""
        for op in ("r", "z", "Q20"):
            for a, b in ((0, 0), (0, 1), (50, 50)):
                num = ho.matrix_element(self.basis, a, b, op, self.rs, self.zs,
                                        newton_cotes.integrate_simpson_2d)
                ex = exact_quadrature.matrix_element_exact(self.basis, a, b, op, 20)
                self.assertAlmostEqual(num, ex, delta=5e-3,
                                       msg=f"{op}_{a},{b}: ho={num}, exact={ex}")

    def test_different_m_zero(self):
        """X_ab = 0 si m_a != m_b"""
        for op in ("1", "r", "z", "Q20"):
            self.assertEqual(ho.matrix_element(self.basis, 0, 100, op, self.rs, self.zs,
                                               newton_cotes.integrate_simpson_2d), 0.0)


class TestHoObservable(unittest.TestCase):
    """observable_ho = Tr(X rho) sur un sous-bloc, comparé à la quadrature exacte."""

    @classmethod
    def setUpClass(cls):
        os.chdir(ROOT)
        cls.basis = nucleus.load_basis()
        cls.rho = nucleus.load_rho_matrix()
        # boîte large : les fonctions de base sont nulles au bord
        cls.rs = np.linspace(0.0, 15.0, 201)    # 200 intervalles (pair)
        cls.zs = np.linspace(-25.0, 25.0, 401)  # 400 intervalles (pair)
        cls.indices = [0, 1, 2, 3, 5, 10, 20, 50]  # petits indices, même m pour certains

    def test_observable_subblock_vs_exact(self):
        """Tr(X rho) sur le sous-bloc = somme des X_ab rho_ab exacts.
        z et Q20 sont polynomiaux : exacts à n=20. r_perp = b sqrt(eta)
        ne l'est pas : la quadrature exacte converge lentement (n=100, delta large)."""
        for op, n, delta in (("z", 20, 2e-2), ("Q20", 20, 2e-2), ("r", 100, 0.1)):
            ho_val = ho.observable_ho(self.basis, op, self.rho, self.rs, self.zs,
                                      newton_cotes.integrate_simpson_2d,
                                      indices=self.indices)
            exact_val = sum(
                self.rho[a, b] * exact_quadrature.matrix_element_exact(self.basis, a, b, op, n)
                for a in self.indices for b in self.indices
            )
            self.assertAlmostEqual(ho_val, exact_val, delta=delta,
                                   msg=f"<{op}>: ho={ho_val}, exact={exact_val}")

    def test_check_orthonormality_ho(self):
        """S ~ I sur un sous-ensemble d'indices"""
        res = ho.check_orthonormality_ho(self.basis, self.rs, self.zs,
                                         newton_cotes.integrate_simpson_2d,
                                         indices=self.indices[:4])
        self.assertLess(res["max_err"], 1e-4)


if __name__ == "__main__":
    unittest.main()
