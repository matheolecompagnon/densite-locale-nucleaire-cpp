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


if __name__ == "__main__":
    unittest.main()
