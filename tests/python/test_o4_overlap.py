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


class TestOverlap(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        os.chdir(ROOT)  # rho_ultimate lit data/rho.arma en chemin relatif


    def test_different_m(self):
        """S_ab = 0 si m_a != m_b"""
        self.skipTest("à écrire (O4)")

    def test_orthonormality(self):
        """max|S - I| < tol sur un sous-ensemble d'indices"""
        self.skipTest("à écrire (O4)")

    def test_symmetry(self):
        """S symétrique"""
        self.skipTest("à écrire (O4)")


if __name__ == "__main__":
    unittest.main()
