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


class TestConvergence(unittest.TestCase):

    def test_slopes(self):
        """pentes mesurées ~ 1, 2, 2, 4"""
        self.skipTest("à écrire (E1)")

    def test_table_shape(self):
        """une ligne par taille de grille"""
        self.skipTest("à écrire (E1)")


if __name__ == "__main__":
    unittest.main()
