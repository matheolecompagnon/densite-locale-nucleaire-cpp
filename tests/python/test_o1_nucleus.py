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
        b = nucleus.load_basis()
        self.assertEqual(b.br, 1.935801664793151)
        self.assertEqual(b.bz, 2.829683956491218)
        self.assertEqual(b.N, 14)
        self.assertEqual(b.Q, 1.3)
        

    def test_rho_matrix(self):
        """O1 : matrice (374, 374) symétrique"""
        test = True
        rho = nucleus.load_rho_matrix()
        (na,nb)=rho.shape
        for a in range(na):
            for b in range(nb):
                if rho[a][b]!=rho[b][a]:
                    test = False
        self.assertTrue(test)
        self.assertEqual(rho.shape, (374,374))

    def test_number_of_states(self):
        """O1 : 374 états"""
        b = nucleus.load_basis()
        rho = nucleus.load_rho_matrix()
        t = nucleus.index_to_triplet(b, rho.shape[0]-1)
        with self.assertRaises(ValueError):
            nucleus.index_to_triplet(b, rho.shape[0])

    def test_index_triplet_roundtrip(self):
        """O1 : index_to_triplet(triplet_to_index(t)) == t pour tous les triplets"""
        b = nucleus.load_basis()
        test = True
        for m in range(b.mMax):
            for n in range(b.nMax[m]):
                for n_z in range(b.n_zMax[m][n]):
                    t = nucleus.index_to_triplet(b, nucleus.triplet_to_index(b,m,n,n_z))
                    if t!=(m,n,n_z):
                        test=False
        self.assertTrue(test)
        ## test des erreurs au niveau des bornes
        with self.assertRaises(ValueError):
            nucleus.index_to_triplet(b, -1)
        with self.assertRaises(ValueError):
            nucleus.index_to_triplet(b, 374)
        with self.assertRaises(ValueError):
            nucleus.triplet_to_index(b,-1,0,0)
        with self.assertRaises(ValueError):
            nucleus.triplet_to_index(b,0,-1,0)
        with self.assertRaises(ValueError):
            nucleus.triplet_to_index(b,0,0,-1)
        with self.assertRaises(ValueError):
            nucleus.triplet_to_index(b, b.mMax,0,0)
        with self.assertRaises(ValueError):
            nucleus.triplet_to_index(b, b.mMax-1, b.nMax[b.mMax-1],0)
        with self.assertRaises(ValueError):
            nucleus.triplet_to_index(b, b.mMax-1, b.nMax[b.mMax-1]-1, b.n_zMax[b.mMax-1][b.nMax[b.mMax-1]-1])

    def test_rho_arma_order(self):
        """O1 : même ordre que les lignes de rho.arma"""
        b = nucleus.load_basis()
        M = nucleus.load_rho_matrix()
        test = True
        for i in range(374):
            mi = nucleus.index_to_triplet(b,i)[0]
            for j in range(374):
                mj = nucleus.index_to_triplet(b,j)[0]
                if mi!=mj and M[i][j]!=0:
                    test=False
            # Pour éviter que la matrice nulle ne passe
            if M[i][i]==0:
                test=False

        self.assertTrue(test)


if __name__ == "__main__":
    unittest.main()
