#!/usr/bin/env python3
"""!
@file test_c2_newton_cotes.py
@author à compléter (responsable de la tâche C2)
@brief Tests unitaires de python/jmmm/c2_newton_cotes.py : à faire passer pour la MR C2.
@details Lancement depuis la racine du dépôt : python3 tests/python/test_c2_newton_cotes.py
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

from jmmm import c2_newton_cotes as newton_cotes  # noqa: E402


class TestNewtonCotes(unittest.TestCase):

    def test_exactness_left_rectangle(self):
        """exacte pour les polynômes de degré 0"""
        self.skipTest("à écrire (C2)")

    def test_exactness_midpoint_trapezoid(self):
        """exacte pour les polynômes de degré 1"""
        self.skipTest("à écrire (C2)")

    def test_exactness_simpson(self):
        """exacte pour les polynômes de degré 3"""
        self.skipTest("à écrire (C2)")

    def test_left_rectangle_error_x_plus_y(self):
        """f = x + y sur [0,1]^2 : erreur exactement Delta_x"""
        self.skipTest("à écrire (C2)")

    def test_simpson_odd_n(self):
        """Simpson avec n impair -> erreur"""
        self.skipTest("à écrire (C2)")

    def test_convergence_orders(self):
        """pentes log-log ~ 1 / 2 / 2 / 4"""
        self.skipTest("à écrire (C2)")

    def test_1d_2d_consistency(self):
        """f(x, y) = g(x) h(y) : intégrale 2D = produit des intégrales 1D"""
        self.skipTest("à écrire (C2)")


if __name__ == "__main__":
    unittest.main()
