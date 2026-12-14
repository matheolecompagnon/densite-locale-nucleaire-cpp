#!/usr/bin/env python3
"""!
@file test_v1_density3d.py
@author à compléter (responsable de la tâche V1)
@brief Tests unitaires de python/jmmm/v1_density3d.py.
@details Lancement depuis la racine du dépôt : python3 tests/python/test_v1_density3d.py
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
from jmmm import o1_nucleus as nucleus  # noqa: E402


class TestDensity3D(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        os.chdir(ROOT)  # rho_ultimate lit data/rho.arma en chemin relatif

    def test_shape(self):
        """forme (32, 32, 64) sur la grille imposée par le sujet"""
        rho3d = density3d.compute_density_3d()
        self.assertEqual(rho3d.shape, (32, 32, 64))
        # densité positive, non nulle
        self.assertGreater(rho3d.max(), 0.0)
        self.assertGreaterEqual(rho3d.min(), 0.0)

    def test_cylindrical_symmetry(self):
        """rho(x, y, z) = rho(sqrt(x^2 + y^2), z) : symétries x -> -x et x <-> y"""
        rho3d = density3d.compute_density_3d(nx=16, ny=16, nz=32)
        np.testing.assert_allclose(rho3d, rho3d[::-1, :, :], rtol=1e-12, atol=1e-30)
        np.testing.assert_allclose(rho3d, rho3d.transpose(1, 0, 2), rtol=1e-12, atol=1e-30)

    def test_consistent_with_rho_2d(self):
        """rho3d[i, j, k] = rho_ultimate(sqrt(x_i^2 + y_j^2), z_k)"""
        nx, ny, nz = 8, 8, 16
        xmax, ymax, zmax = 10.0, 10.0, 20.0
        rho3d = density3d.compute_density_3d(nx, ny, nz, xmax, ymax, zmax)
        x = np.linspace(-xmax, xmax, nx)
        y = np.linspace(-ymax, ymax, ny)
        z = np.linspace(-zmax, zmax, nz)
        xx, yy = np.meshgrid(x, y, indexing="ij")
        r = np.sqrt(xx * xx + yy * yy).ravel()
        rho2d = np.asarray(nucleus.rho(r, z), dtype=np.float64).reshape(nx, ny, nz)
        np.testing.assert_allclose(rho3d, rho2d, rtol=1e-12, atol=1e-30)

    def test_custom_box(self):
        """les bornes sont paramétrables"""
        rho3d = density3d.compute_density_3d(nx=4, ny=6, nz=8,
                                             xmax=5.0, ymax=7.0, zmax=9.0)
        self.assertEqual(rho3d.shape, (4, 6, 8))


if __name__ == "__main__":
    unittest.main()
