#!/usr/bin/env python3
"""!
@file test_o1_nucleus.py
@author à compléter (responsable de la tâche O1)
@brief Tests unitaires de python/jmmm/o1_nucleus.py : à faire passer pour la MR O1 (et B0 pour test_b_perp_bz_parameters).
@details Lancement depuis la racine du dépôt : python3 tests/python/test_o1_nucleus.py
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

from jmmm import o1_nucleus as nucleus  # noqa: E402


class TestNucleus(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        os.chdir(ROOT)  # rho_ultimate lit data/rho.arma en chemin relatif


    def test_b_perp_bz_parameters(self):
        """B0 : BR, BZ égaux aux valeurs du sujet (br = 1.935801664793151, bz = 2.829683956491218)"""
        self.skipTest("à écrire (B0)")

    def test_rho_matrix(self):
        """matrice (374, 374) symétrique"""
        self.skipTest("à écrire (O1)")

    def test_number_of_states(self):
        """O1 : 374 états"""
        self.skipTest("à écrire (O1)")

    def test_index_triplet_roundtrip(self):
        """O1 : index_to_triplet(triplet_to_index(t)) == t pour tous les triplets"""
        self.skipTest("à écrire (O1)")

    def test_rho_arma_order(self):
        """O1 : même ordre que les lignes de rho.arma"""
        self.skipTest("à écrire (O1)")


if __name__ == "__main__":
    unittest.main()
