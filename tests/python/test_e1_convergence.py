#!/usr/bin/env python3
"""!
@file test_e1_convergence.py
@author à compléter (responsable de la tâche E1)
@brief Tests unitaires de python/jmmm/e1_convergence.py : à faire passer pour la MR E1.
@details Lancement depuis la racine du dépôt : python3 tests/python/test_e1_convergence.py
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

from jmmm import e1_convergence as convergence  # noqa: E402
from jmmm import c2_newton_cotes as newton_cotes  # noqa: E402


class TestConvergence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        os.chdir(ROOT)  # rho_ultimate lit data/rho.arma en chemin relatif

    def test_slopes(self):
        """pentes mesurées ~ 1, 2, 2, 4"""
        # On prend <r>. Le terme en h du rectangle à gauche est minuscule
        # (l'intégrande est presque nul au bord) : pour Q20 il est caché par
        # le terme en h^2, bien plus gros, et on mesure une pente de 2.
        # Grilles plus petites que 40 x 80 : pas encore dans le régime asymptotique.
        tailles = [(40, 80), (80, 160), (160, 320)]
        attendus = [
            (newton_cotes.integrate_left_rectangle_2d, 1),
            (newton_cotes.integrate_midpoint_2d, 2),
            (newton_cotes.integrate_trapezoid_2d, 2),
            (newton_cotes.integrate_simpson_2d, 4),
        ]
        for integ, ordre in attendus:
            table = convergence.convergence_table("r", integ, tailles)
            self.assertAlmostEqual(convergence.slope(table), ordre, delta=0.2,
                                   msg=integ.__name__)

    def test_table_shape(self):
        """une ligne par taille de grille"""
        tailles = [(10, 20), (20, 40), (40, 80)]
        table = convergence.convergence_table("z", newton_cotes.integrate_trapezoid_2d, tailles)
        self.assertEqual(table.shape, (3, 5))
        for i, (n_r, n_z) in enumerate(tailles):
            self.assertEqual(table[i, 0], n_r)
            self.assertEqual(table[i, 1], n_z)


if __name__ == "__main__":
    unittest.main()
