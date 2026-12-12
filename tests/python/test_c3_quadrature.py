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
        n = 4  # degré maximal exact = 2*4 - 1 = 7
        xs, ws = np.polynomial.legendre.leggauss(n)

        # P(x) = 3x^7 - 2x^6 + x - 5 sur [-1, 1] avec omega(x) = 1 :
        # int_{-1}^1 x^7 dx = 0 (fonction impaire)
        # int_{-1}^1 (-2 x^6) dx = -2 * [x^7 / 7]_{-1}^1 = -2 * (2 / 7) = -4/7
        # int_{-1}^1 x dx = 0 (fonction impaire)
        # int_{-1}^1 (-5) dx = -5 * 2 = -10
        # Total = -10 - 4/7 = -74/7
        poly_exact = lambda x: 3.0 * np.power(x, 7) - 2.0 * np.power(x, 6) + x - 5.0
        exact_val = -74.0 / 7.0

        approx_1d = quadrature.quadrature_1d(poly_exact, xs, ws)
        self.assertAlmostEqual(float(approx_1d), exact_val, places=11)

        # Quadrature 2D produit tensoriel sur [-1, 1]^2 avec g(x, y) = p(x) * q(y) :
        # p(x) = x^5 + 2x -> int_{-1}^1 (x^5 + 2x) dx = 0 + 0 = 0
        # q(y) = y^4 - 3y^2 + 1 -> int_{-1}^1 (y^4 - 3y^2 + 1) dy = 2/5 - 3*(2/3) + 2 = 2/5 - 2 + 2 = 2/5
        # Intégrale 2D = (int p) * (int q) = 0 * (2/5) = 0.0
        p = lambda x: np.power(x, 5) + 2.0 * x
        q = lambda y: np.power(y, 4) - 3.0 * np.power(y, 2) + 1.0
        g_2d = lambda gx, gy: np.outer(p(gx), q(gy))

        exact_2d = 0.0
        approx_2d = quadrature.quadrature_2d(g_2d, xs, ws, xs, ws)
        self.assertAlmostEqual(float(approx_2d), exact_2d, places=11)

    def test_exactness_laguerre(self):
        """exacte jusqu'au degré 2n - 1 (laggauss)"""
        n = 3  # degré maximal exact = 2*3 - 1 = 5
        xs, ws = np.polynomial.laguerre.laggauss(n)

        # Poids omega(x) = exp(-x) sur [0, +inf), avec int_0^inf x^k exp(-x) dx = k! :
        # P(x) = 2x^5 - 3x^3 + 4x + 1
        # 2 * int_0^inf x^5 e^{-x} dx = 2 * 5! = 2 * 120 = 240
        # -3 * int_0^inf x^3 e^{-x} dx = -3 * 3! = -3 * 6 = -18
        # 4 * int_0^inf x^1 e^{-x} dx = 4 * 1! = 4 * 1 = 4
        # 1 * int_0^inf x^0 e^{-x} dx = 1 * 0! = 1 * 1 = 1
        # Total = 240 - 18 + 4 + 1 = 227.0
        poly_exact = lambda x: (
            2.0 * np.power(x, 5)
            - 3.0 * np.power(x, 3)
            + 4.0 * x
            + 1.0
        )
        exact_val = 227.0

        approx = quadrature.quadrature_1d(poly_exact, xs, ws)
        self.assertAlmostEqual(float(approx), exact_val, places=10)

    def test_exactness_hermite(self):
        """exacte jusqu'au degré 2n - 1 (hermgauss)"""
        n = 3  # degré maximal exact = 2*3 - 1 = 5
        xs, ws = np.polynomial.hermite.hermgauss(n)

        # Poids omega(x) = exp(-x^2) sur (-inf, +inf) :
        # int_{-inf}^inf x^(2k+1) e^{-x^2} dx = 0 (termes impairs nuls)
        # int_{-inf}^inf e^{-x^2} dx = sqrt(pi)
        # int_{-inf}^inf x^2 e^{-x^2} dx = sqrt(pi) / 2
        # int_{-inf}^inf x^4 e^{-x^2} dx = 3 * sqrt(pi) / 4
        # P(x) = x^4 + 2x^3 - 5x^2 + 7x + 3
        # Total = (3/4)*sqrt(pi) + 0 - 5*(1/2)*sqrt(pi) + 0 + 3*sqrt(pi)
        #       = (3/4 - 10/4 + 12/4) * sqrt(pi) = (5/4) * sqrt(pi)
        poly_exact = lambda x: (
            np.power(x, 4)
            + 2.0 * np.power(x, 3)
            - 5.0 * np.power(x, 2)
            + 7.0 * x
            + 3.0
        )
        exact_val = 1.25 * np.sqrt(np.pi)

        approx = quadrature.quadrature_1d(poly_exact, xs, ws)
        self.assertAlmostEqual(float(approx), float(exact_val), places=10)

    def test_size_mismatch(self):
        """len(xs) != len(ws) -> erreur"""
        g_1d = lambda x: x**2
        xs = np.array([0.0, 1.0, 2.0])
        ws_short = np.array([0.5, 0.5])

        with self.assertRaises(ValueError):
            quadrature.quadrature_1d(g_1d, xs, ws_short)

        g_2d = lambda gx, gy: np.outer(gx, gy)
        with self.assertRaises(ValueError):
            quadrature.quadrature_2d(g_2d, xs, ws_short, xs, xs)

        with self.assertRaises(ValueError):
            quadrature.quadrature_2d(g_2d, xs, xs, xs, ws_short)


if __name__ == "__main__":
    unittest.main()