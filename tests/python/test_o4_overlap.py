#!/usr/bin/env python3
"""!
@file test_o4_overlap.py
@author à compléter (responsable de la tâche O4)
@brief Tests unitaires de python/jmmm/o4_overlap.py : à faire passer pour la MR O4.
@details Lancement depuis la racine du dépôt : python3 tests/python/test_o4_overlap.py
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

from jmmm import o4_overlap as overlap  # noqa: E402
from jmmm import o1_nucleus as nucleus  # noqa: E402
from jmmm import c2_newton_cotes as newton_cotes  # noqa: E402


class TestOverlap(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        os.chdir(ROOT)  # rho_ultimate lit data/rho.arma en chemin relatif
        cls.basis = nucleus.load_basis()
        # boîte assez grande pour que les fonctions de base soient nulles au bord
        # avec 200 x 400 l'erreur de Simpson est vers 2e-6, trop pour tol = 1e-6
        cls.rs = np.linspace(0.0, 15.0, 401)
        cls.zs = np.linspace(-25.0, 25.0, 801)

    def S(self, a, b):
        return overlap.compute_overlap(self.basis, a, b, self.rs, self.zs,
                                         newton_cotes.integrate_simpson_2d)

    def test_different_m(self):
        """S_ab = 0 si m_a != m_b"""
        # 0 = (0, 0, 0), 100 = (1, 2, 0), 373 = (13, 0, 0)
        for a, b in ((0, 100), (100, 373), (0, 373)):
            self.assertNotEqual(nucleus.index_to_triplet(self.basis, a)[0],
                                nucleus.index_to_triplet(self.basis, b)[0])
            self.assertEqual(self.S(a, b), 0.0)

    def test_orthonormality(self):
        """max|S - I| < tol sur un sous-ensemble d'indices"""
        indices = [0, 1, 2, 5, 20, 50, 100, 200, 300, 373]
        res = overlap.check_orthonormality(self.basis, self.rs, self.zs,
                                           newton_cotes.integrate_simpson_2d,
                                           tol=1e-6, indices=indices)
        self.assertTrue(res["ok"], f"max_err = {res['max_err']} en {res['argmax']}")

    def test_symmetry(self):
        """S symétrique"""
        # couples de même m (sinon S_ab = S_ba = 0, le test ne dirait rien)
        for a, b in ((0, 3), (2, 7), (1, 10)):
            self.assertAlmostEqual(self.S(a, b), self.S(b, a), delta=1e-14)


if __name__ == "__main__":
    unittest.main()
