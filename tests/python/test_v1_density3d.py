#!/usr/bin/env python3
"""!
@file test_v1_density3d.py
@author à compléter (responsable de la tâche V1)
@brief Tests unitaires de python/jmmm/v1_density3d.py : à faire passer pour la MR V1.
@details Lancement depuis la racine du dépôt : python3 tests/python/test_v1_density3d.py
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

from jmmm import v1_density3d as density3d  # noqa: E402


class TestDensity3D(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        os.chdir(ROOT)  # rho_ultimate lit data/rho.arma en chemin relatif


    def test_shape(self):
        """forme (32, 32, 64)"""
        self.skipTest("à écrire (V1)")

    def test_cylindrical_symmetry(self):
        """rho(x, y, z) = rho(sqrt(x^2 + y^2), z)"""
        self.skipTest("à écrire (V1)")


if __name__ == "__main__":
    unittest.main()
