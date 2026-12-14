#!/usr/bin/env python3
"""!
@file test_e2_exact_quadrature.py
@author à compléter (responsable de la tâche E2)
@brief Tests unitaires de python/jmmm/e2_exact_quadrature.py : à faire passer pour la MR E2.
@details Lancement depuis la racine du dépôt : python3 tests/python/test_e2_exact_quadrature.py
         Retirer chaque self.skipTest(...) en écrivant le test.
@date 2026-12-02
@copyright Copyright (c) 2026
"""
import os
import sys
import unittest

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "python"))

from jmmm import e2_exact_quadrature as exact_quadrature  # noqa: E402
from jmmm import o1_nucleus as nucleus  # noqa: E402
from jmmm import c2_newton_cotes as newton_cotes  # noqa: E402
from jmmm import o2_o3_observables as observables  # noqa: E402


class TestExactQuadrature(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        os.chdir(ROOT)  # rho_ultimate lit data/rho.arma en chemin relatif
        cls.basis = nucleus.load_basis()

    def max_err(self, n_points):
        """max |S_ab - delta_ab| sur les 374 x 374 couples"""
        err = 0.0
        for a in range(374):
            for b in range(374):
                s = exact_quadrature.compute_overlap_exact(self.basis, a, b, n_points)
                attendu = 1.0 if a == b else 0.0
                err = max(err, abs(s - attendu))
        return err

    def test_identity_machine_precision(self):
        """S = I à 1e-12"""
        # n_z va jusqu'à 17 : H_17 H_17 est de degré 34, il faut 18 points
        self.assertLess(self.max_err(18), 1e-12)

    def test_not_enough_points(self):
        """avec 17 points, H_17 H_17 (degré 34) n'est plus intégré exactement"""
        # c'est même pire : les 17 noeuds sont les racines de H_17, donc
        # Z(., 17) s'annule sur tous les noeuds et on trouve S_aa = 0 au lieu de 1
        self.assertGreater(self.max_err(17), 0.5)

    def test_vanishing_at_roots(self):
        """Z(., 17) s'annule aux 17 noeuds de Gauss-Hermite (racines de H_17)"""
        # indice 17 = (m=0, n=0, n_z=17)
        self.assertEqual(nucleus.index_to_triplet(self.basis, 17), (0, 0, 17))
        self.assertAlmostEqual(exact_quadrature.compute_overlap_exact(self.basis, 17, 17, 17),
                               0.0, delta=1e-12)


class TestExactMatrixElements(unittest.TestCase):
    """matrix_element_exact pour op dans {1, r, z, Q20}, comparé à l'intégration
    2D directe de psi_a X psi_b r sur une grande boîte (Simpson)."""

    @classmethod
    def setUpClass(cls):
        os.chdir(ROOT)
        cls.basis = nucleus.load_basis()
        cls.rs = np.linspace(0.0, 15.0, 101)    # 100 intervalles (pair)
        cls.zs = np.linspace(-25.0, 25.0, 201)  # 200 intervalles (pair)

    def element_numerique(self, a, b, op):
        # X_ab = 2 pi int int psi_a X psi_b r dr dz, psi = R x Z (m_a = m_b)
        ma, na, nza = nucleus.index_to_triplet(self.basis, a)
        mb, nb, nzb = nucleus.index_to_triplet(self.basis, b)
        if ma != mb:
            return 0.0
        kernels = {
            "1":   lambda R, Z: R,
            "r":   lambda R, Z: R * R,
            "z":   lambda R, Z: Z * R,
            "Q20": lambda R, Z: 0.25 * np.sqrt(5.0 / np.pi) * (2 * Z**2 - R**2) * R,
        }
        ker = kernels[op]

        def f(xs, ys):
            R = np.asarray(self.basis.rPart(xs, ma, na))
            Z = np.asarray(self.basis.zPart(ys, nza))
            Ra = np.outer(R, Z)  # psi_a
            Rb = np.asarray(self.basis.rPart(xs, mb, nb))
            Zb = np.asarray(self.basis.zPart(ys, nzb))
            R, Z = np.meshgrid(xs, ys, indexing="ij")
            return Ra * ker(R, Z) * np.outer(Rb, Zb)

        return 2.0 * np.pi * newton_cotes.integrate_simpson_2d(f, self.rs, self.zs)

    def test_overlap_matches_numerical(self):
        """op = '1' : cohérent avec l'intégration 2D directe"""
        for a, b in ((0, 0), (0, 1), (0, 3), (50, 50), (373, 373)):
            num = self.element_numerique(a, b, "1")
            ex = exact_quadrature.matrix_element_exact(self.basis, a, b, "1", 20)
            self.assertAlmostEqual(ex, num, delta=2e-4,
                                   msg=f"S_{a},{b}: exact={ex}, num={num}")

    def test_operators_match_numerical(self):
        """op = r, z, Q20 : cohérent avec l'intégration 2D directe"""
        for op, delta in (("r", 5e-3), ("z", 5e-3), ("Q20", 5e-3)):
            for a, b in ((0, 0), (0, 1), (50, 50)):
                num = self.element_numerique(a, b, op)
                ex = exact_quadrature.matrix_element_exact(self.basis, a, b, op, 20)
                self.assertAlmostEqual(ex, num, delta=delta,
                                       msg=f"{op}_{a},{b}: exact={ex}, num={num}")

    def test_different_m_zero(self):
        """X_ab = 0 si m_a != m_b, quel que soit op"""
        # 0 = (0,0,0) et 100 = (1,2,0) : m différents
        self.assertNotEqual(nucleus.index_to_triplet(self.basis, 0)[0],
                            nucleus.index_to_triplet(self.basis, 100)[0])
        for op in ("1", "r", "z", "Q20"):
            self.assertEqual(exact_quadrature.matrix_element_exact(self.basis, 0, 100, op, 20), 0.0)

    def test_unknown_operator(self):
        with self.assertRaises(ValueError):
            exact_quadrature.matrix_element_exact(self.basis, 0, 0, "x", 20)


class TestExactObservables(unittest.TestCase):
    """observable_quadrature = Tr(X rho) par quadrature exacte terme à terme."""

    @classmethod
    def setUpClass(cls):
        os.chdir(ROOT)
        cls.basis = nucleus.load_basis()
        cls.rho = nucleus.load_rho_matrix()
        cls.rs = np.linspace(0.0, 12.0, 161)    # 160 intervalles (pair)
        cls.zs = np.linspace(-20.0, 20.0, 321)  # 320 intervalles (pair)

    def test_particle_number_is_trace(self):
        """<1> = Tr(rho) = 260 à la précision machine (n=20)"""
        v = exact_quadrature.observable_quadrature(self.basis, "1", self.rho, 20)
        self.assertAlmostEqual(v, float(np.trace(self.rho)), delta=1e-8)

    def test_z_centered(self):
        """<z> ~ 0 (noyau centré)"""
        v = exact_quadrature.observable_quadrature(self.basis, "z", self.rho, 20)
        self.assertAlmostEqual(v, 0.0, delta=1e-3)

    def test_observables_match_simpson(self):
        """<r>, <z>, <Q20> exacts (n=20, n=100 pour r) cohérents avec Simpson 2D"""
        for op, n, delta in (("r", 20, 2e-3), ("z", 20, 2e-3), ("Q20", 20, 2e-3)):
            exact = exact_quadrature.observable_quadrature(self.basis, op, self.rho, n)
            simpson = observables.compute_observable(op, self.rs, self.zs,
                                                     newton_cotes.integrate_simpson_2d)
            self.assertAlmostEqual(exact, simpson, delta=delta,
                                   msg=f"<{op}>: exact={exact}, simpson={simpson}")

    def test_approx_is_not_exact(self):
        """avec peu de noeuds la quadrature n'est qu'approchée"""
        exact = exact_quadrature.observable_quadrature(self.basis, "Q20", self.rho, 20)
        approx = exact_quadrature.observable_quadrature(self.basis, "Q20", self.rho, 10)
        self.assertGreater(abs(approx - exact), 1.0)

    def test_r_perp_exact_at_20(self):
        """<r_perp> exact à n=20 (Gauss-Hermite en r, repli pair) : stable à n=30"""
        v20 = exact_quadrature.observable_quadrature(self.basis, "r", self.rho, 20)
        v30 = exact_quadrature.observable_quadrature(self.basis, "r", self.rho, 30)
        self.assertAlmostEqual(v20, v30, delta=1e-9)

    def test_r_moment_analytic(self):
        """X_00(r) = b_perp sqrt(pi)/2 analytique, retrouvée à 1e-12 dès n=15
        (moment radial en u = r/b_perp par Gauss-Hermite, repli [0,inf) -> R)"""
        expected = nucleus.BR * np.sqrt(np.pi) / 2.0
        for n in (15, 20):
            v = exact_quadrature.matrix_element_exact(self.basis, 0, 0, "r", n)
            self.assertAlmostEqual(v, expected, delta=1e-12, msg=f"n={n}: {v} vs {expected}")

    def test_r_approx_not_exact(self):
        """à n=14 (< 15 requis pour r_perp), la quadrature n'est qu'approchée"""
        exact = exact_quadrature.observable_quadrature(self.basis, "r", self.rho, 20)
        approx = exact_quadrature.observable_quadrature(self.basis, "r", self.rho, 14)
        self.assertGreater(abs(approx - exact), 1e-2)


if __name__ == "__main__":
    unittest.main()
