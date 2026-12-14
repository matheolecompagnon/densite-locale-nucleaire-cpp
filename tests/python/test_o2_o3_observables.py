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
from jmmm import o1_nucleus as nucleus  # noqa: E402
from jmmm import c2_newton_cotes as newton_cotes  # noqa: E402


class TestObservables(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        os.chdir(ROOT)  # rho_ultimate lit data/rho.arma en chemin relatif


    def test_kernels_asymmetric_points(self):
        """O2 : valeurs sur des points (r, z) asymétriques"""
        xs = np.array([0.5, 1.0, 2.0])
        ys = np.array([-1.0, 3.0])
        c = 0.25 * np.sqrt(5.0 / np.pi)

        K_r = observables.observable_kernel("r")(xs, ys)
        K_z = observables.observable_kernel("z")(xs, ys)
        K_q = observables.observable_kernel("Q20")(xs, ys)

        for i in range(len(xs)):
            for j in range(len(ys)):
                r, z = xs[i], ys[j]
                self.assertAlmostEqual(K_r[i, j], r * r, delta=1e-12)
                self.assertAlmostEqual(K_z[i, j], z * r, delta=1e-12)
                self.assertAlmostEqual(K_q[i, j], c * (2 * z * z - r * r) * r, delta=1e-12)

    def test_kernels_shape(self):
        """O2 : forme (len(xs), len(ys))"""
        xs = np.linspace(0.0, 5.0, 7)
        ys = np.linspace(-4.0, 4.0, 4)
        for op in ("r", "z", "Q20"):
            K = observables.observable_kernel(op)(xs, ys)
            self.assertEqual(K.shape, (7, 4))

    def test_unknown_operator(self):
        """O2 : opérateur inconnu -> erreur"""
        with self.assertRaises(ValueError):
            observables.observable_kernel("foo")

    def test_particle_number(self):
        """O3 : <1> ~ Tr(rho)"""
        # <1> = 2 pi int int r_perp rho : pas d'opérateur "1" dans
        # observable_kernel, on écrit le noyau r_perp ici
        rs = np.linspace(0.0, 12.0, 201)
        zs = np.linspace(-20.0, 20.0, 401)
        f = lambda x, y: x[:, None] * nucleus.rho(x, y)
        nb = 2 * np.pi * newton_cotes.integrate_simpson_2d(f, rs, zs)

        trace = np.trace(nucleus.load_rho_matrix())
        self.assertAlmostEqual(nb, trace, delta=1e-3)

    def test_methods_agree(self):
        """O3 : trapèzes et Simpson concordent quand la grille s'affine"""
        for op in ("r", "z", "Q20"):
            ecarts = []
            for n_r, n_z in ((50, 100), (100, 200), (200, 400)):
                rs = np.linspace(0.0, 12.0, n_r + 1)
                zs = np.linspace(-20.0, 20.0, n_z + 1)
                trap = observables.compute_observable(op, rs, zs, newton_cotes.integrate_trapezoid_2d)
                simp = observables.compute_observable(op, rs, zs, newton_cotes.integrate_simpson_2d)
                ecarts.append(abs(trap - simp))
            # l'écart diminue à chaque raffinement
            self.assertLess(ecarts[1], ecarts[0])
            self.assertLess(ecarts[2], ecarts[1])

    def test_z_zero_if_symmetric(self):
        """O3 : <z> ~ 0 si la densité est symétrique"""
        rs = np.linspace(0.0, 12.0, 201)
        zs = np.linspace(-20.0, 20.0, 401)  # grille symétrique en z
        z_moy = observables.compute_observable("z", rs, zs, newton_cotes.integrate_simpson_2d)
        self.assertAlmostEqual(z_moy, 0.0, delta=1e-3)


if __name__ == "__main__":
    unittest.main()
