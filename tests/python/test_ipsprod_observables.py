#!/usr/bin/env python3
"""!
@file test_ipsprod_observables.py
@author Mathéo Lecompagnon
@brief Test d'intégration IPS-PROD : cohérence des méthodes du tableau du sujet.
@details Pour chaque observable (<r_perp>, <z>, <Q20>) et <1> = Tr(rho) :
         - intégration sur boîte (rectangles / trapèzes / Simpson, rho via le binding)
         - quadrature exacte terme à terme (e2, Gauss-Hermite x Gauss-Laguerre/Hermite)
         toutes les méthodes doivent donner le même résultat.
@details Lancement depuis la racine du dépôt : python3 tests/python/test_ipsprod_observables.py
@copyright Copyright (c) 2026
"""
import os
import sys
import unittest

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "python"))

from jmmm import o1_nucleus as nucleus  # noqa: E402
from jmmm import c2_newton_cotes as newton_cotes  # noqa: E402
from jmmm import o2_o3_observables as observables  # noqa: E402
from jmmm import e2_exact_quadrature as exact_quadrature  # noqa: E402


class TestMethodesCoherentes(unittest.TestCase):
    """Les colonnes du tableau du sujet doivent coïncider."""

    @classmethod
    def setUpClass(cls):
        os.chdir(ROOT)
        cls.basis = nucleus.load_basis()
        cls.rho = nucleus.load_rho_matrix()
        # boîte [0,12] x [-20,20], grille 160 x 320 (intervalles pairs pour Simpson)
        cls.rs = np.linspace(0.0, 12.0, 161)
        cls.zs = np.linspace(-20.0, 20.0, 321)

    def box(self, op):
        return observables.compute_observable(op, self.rs, self.zs,
                                              newton_cotes.integrate_simpson_2d)

    def test_particle_number_box_vs_trace(self):
        """<1> = 2 pi int int r rho dr dz (Simpson) = Tr(rho) = 260"""
        def f1(xs, ys):
            return xs[:, None] * nucleus.rho(xs, ys)
        v = 2.0 * np.pi * newton_cotes.integrate_simpson_2d(f1, self.rs, self.zs)
        self.assertAlmostEqual(v, float(np.trace(self.rho)), delta=1e-4)
        # et par quadrature exacte (op "1" = Tr(rho) aussi)
        v_exact = exact_quadrature.observable_quadrature(self.basis, "1", self.rho, 20)
        self.assertAlmostEqual(v_exact, float(np.trace(self.rho)), delta=1e-8)

    def test_simpson_vs_exact(self):
        """Simpson (boîte) et quadrature exacte (n=20) coïncident"""
        for op, delta in (("r", 2e-3), ("z", 2e-3), ("Q20", 2e-3)):
            simpson = self.box(op)
            exact = exact_quadrature.observable_quadrature(self.basis, op, self.rho, 20)
            self.assertAlmostEqual(simpson, exact, delta=delta,
                                   msg=f"<{op}>: simpson={simpson}, exact={exact}")

    def test_rect_trap_proches(self):
        """rectangles et trapèzes approchent la valeur exacte (erreur plus grande)"""
        for op, delta in (("r", 5e-2), ("z", 5e-3), ("Q20", 2e-1)):
            exact = exact_quadrature.observable_quadrature(self.basis, op, self.rho, 20)
            for integ in (newton_cotes.integrate_left_rectangle_2d,
                          newton_cotes.integrate_trapezoid_2d):
                v = observables.compute_observable(op, self.rs, self.zs, integ)
                self.assertAlmostEqual(v, exact, delta=delta,
                                       msg=f"<{op}> {integ.__name__}: {v} vs {exact}")

    def test_z_is_zero(self):
        """<z> ~ 0 : noyau centré sur l'axe z"""
        for op_method in (self.box,
                          lambda op: exact_quadrature.observable_quadrature(self.basis, op, self.rho, 20)):
            self.assertAlmostEqual(op_method("z"), 0.0, delta=5e-3)

    def test_q20_positive(self):
        """<Q20> > 0 : noyau allongé le long de z"""
        self.assertGreater(self.box("Q20"), 0.0)
        self.assertGreater(
            exact_quadrature.observable_quadrature(self.basis, "Q20", self.rho, 20), 0.0)


if __name__ == "__main__":
    unittest.main()
