#!/usr/bin/env python3
"""!
@file test_o2_o3_observables.py
@author à compléter (responsable de la tâche O2 / O3)
@brief Tests unitaires de python/jmmm/o2_o3_observables.py : à faire passer pour la MR O2 / O3.
@details Lancement depuis la racine du dépôt : python3 tests/python/test_o2_o3_observables.py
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

from jmmm import o2_o3_observables as observables  # noqa: E402


class TestObservables(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        os.chdir(ROOT)  # rho_ultimate lit data/rho.arma en chemin relatif


    def test_kernels_asymmetric_points(self):
        """O2 : valeurs sur des points (r, z) asymétriques"""
        self.skipTest("à écrire (O2 / O3)")

    def test_kernels_shape(self):
        """O2 : forme (len(xs), len(ys))"""
        self.skipTest("à écrire (O2 / O3)")

    def test_unknown_operator(self):
        """O2 : opérateur inconnu -> erreur"""
        self.skipTest("à écrire (O2 / O3)")

    def test_particle_number(self):
        """O3 : <1> ~ Tr(rho)"""
        self.skipTest("à écrire (O2 / O3)")

    def test_methods_agree(self):
        """O3 : trapèzes et Simpson concordent quand la grille s'affine"""
        self.skipTest("à écrire (O2 / O3)")

    def test_z_zero_if_symmetric(self):
        """O3 : <z> ~ 0 si la densité est symétrique"""
        self.skipTest("à écrire (O2 / O3)")


if __name__ == "__main__":
    unittest.main()
