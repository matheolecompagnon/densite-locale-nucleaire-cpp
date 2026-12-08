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


class TestExactQuadrature(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        os.chdir(ROOT)  # rho_ultimate lit data/rho.arma en chemin relatif


    def test_identity_machine_precision(self):
        """S = I à 1e-12"""
        self.skipTest("à écrire (E2)")


if __name__ == "__main__":
    unittest.main()
