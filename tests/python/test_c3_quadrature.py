#!/usr/bin/env python3
"""!
@file test_c3_quadrature.py
@author à compléter (responsable de la tâche C3)
@brief Tests unitaires de python/jmmm/c3_quadrature.py : à faire passer pour la MR C3.
@details Lancement depuis la racine du dépôt : python3 tests/python/test_c3_quadrature.py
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

from jmmm import c3_quadrature as quadrature  # noqa: E402


class TestQuadrature(unittest.TestCase):

    def test_exactness_legendre(self):
        """exacte jusqu'au degré 2n - 1 (leggauss)"""
        self.skipTest("à écrire (C3)")

    def test_exactness_laguerre(self):
        """exacte jusqu'au degré 2n - 1 (laggauss)"""
        self.skipTest("à écrire (C3)")

    def test_exactness_hermite(self):
        """exacte jusqu'au degré 2n - 1 (hermgauss)"""
        self.skipTest("à écrire (C3)")

    def test_size_mismatch(self):
        """len(xs) != len(ws) -> erreur"""
        self.skipTest("à écrire (C3)")


if __name__ == "__main__":
    unittest.main()
