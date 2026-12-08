#!/usr/bin/env python3
"""!
@file test_c1_weighted_sum.py
@author à compléter (responsable de la tâche C1)
@brief Tests unitaires de python/jmmm/c1_weighted_sum.py : à faire passer pour la MR C1.
@details Lancement depuis la racine du dépôt : python3 tests/python/test_c1_weighted_sum.py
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

from jmmm import c1_weighted_sum as weighted_sum  # noqa: E402


class TestWeightedSum(unittest.TestCase):

    def test_1d_matches_naive_loop(self):
        """weighted_sum_1d == double boucle naïve sur des tableaux aléatoires"""
        self.skipTest("à écrire (C1)")

    def test_2d_matches_naive_loop(self):
        """weighted_sum_2d == double boucle naïve sur des tableaux aléatoires"""
        self.skipTest("à écrire (C1)")

    def test_shape_mismatch(self):
        """formes incompatibles -> erreur"""
        self.skipTest("à écrire (C1)")


if __name__ == "__main__":
    unittest.main()
