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

from jmmm import c1_weighted_sum  as c1


class TestWeightedSum(unittest.TestCase):

    def test_1d_matches_naive_loop(self):
        """weighted_sum_1d == boucle naïve sur des tableaux"""

        fun_poly = lambda x: np.power(x, 8) - 4 * np.power(x, 2) - 3 * x + 2.0
        fun_trigo = lambda t: (
            np.exp(-0.35 * t) * np.sin(3 * np.power(t, 2) + 0.5) + 4 * np.cos(12 * t)
        )
        fun_bizzare = lambda t: (
            18.0 / np.cosh(25.0 * (t - 0.37)) ** 2
            - (1.0 + 0.6 * np.sin(1.7 * t) * np.exp(-0.1 * np.power(t, 2)))
            + 2.5 * np.abs(np.sin(7.0 * t)) * np.cos(29.0 * t)
        )

        # 10 points répartis sur [0, 1]
        x = np.array([0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9])

        # Exemple de 10 poids (somme = 1.0)
        w = np.array([0.05, 0.08, 0.10, 0.12, 0.15, 0.15, 0.12, 0.10, 0.08, 0.05])

        for fun in (fun_poly, fun_trigo, fun_bizzare):
            y = fun(x)
            sum_naif = 0.0
            for i in range(len(w)):
                sum_naif += y[i] * w[i]

        sum_poly_naif = 0.0
        for i in range(10) :
            sum_poly_naif += fun_poly(x[i])*w[i]
        
        y = fun_poly(x)
        sum_poly_pond = c1.weighted_sum_1d(w,y)

        self.assertAlmostEqual(float(sum_poly_pond), float(sum_poly_naif), delta=1e-6)

        fun_poly_2d = lambda x, y: (
            np.power(x, 4) * np.power(y, 2)
            - 3.0 * x * np.power(y, 3)
            + 2.0 * y
            - 1.0
        )
        fun_trigo_2d = lambda x, y: (
            np.exp(-0.25 * (x + y)) * np.sin(3.0 * np.power(x, 2) + 2.0 * y)
            + 2.5 * np.cos(7.0 * x - 5.0 * y)
        )
        fun_bizzare_2d = lambda x, y: (
            12.0 / np.cosh(15.0 * (x - 0.4)) ** 2 * np.exp(-8.0 * np.power(y - 0.6, 2))
            + 1.5 * np.abs(np.sin(6.0 * x + 4.0 * y)) * np.cos(11.0 * y)
        )

        sum_trigo_naif = 0.0
        for i in range(10) :
            sum_trigo_naif += fun_trigo(x[i])*w[i]
        
        y = fun_trigo(x)
        sum_trigo_pond = c1.weighted_sum_1d(w,y)

        X, Y = np.meshgrid(x, y, indexing="ij")

        for fun_2d in (fun_poly_2d, fun_trigo_2d, fun_bizzare_2d):
            V = fun_2d(X, Y)
            sum_naif = 0.0
            for i in range(len(wx)):
                for j in range(len(wy)):
                    sum_naif += wx[i] * wy[j] * V[i, j]

            sum_pond = c1_weighted_sum.weighted_sum_2d(V, wx, wy)
            self.assertAlmostEqual(float(sum_naif), float(sum_pond), delta=1e-10)

        sum_bizzare_naif = 0.0
        for i in range(10) :
            sum_bizzare_naif += fun_bizzare(x[i])*w[i]
        
        y = fun_bizzare(x)
        sum_bizzare_pond = c1.weighted_sum_1d(w,y)

        self.assertAlmostEqual(float(sum_bizzare_naif), float(sum_bizzare_pond), delta=1e-6)


def test_2d_matches_naive_loop(self):
    """weighted_sum_2d == double boucle naïve sur des tableaux"""

    # 1. Calcule P(x, y) = x^4 * y^2 - 3 * x * y^3 + 2 * y - 1
    fun_poly_2d = lambda x, y: (
        np.power(x, 4) * np.power(y, 2)
        - 3.0 * x * np.power(y, 3)
        + 2.0 * y
        - 1.0
    )

    # 2. Calcule f(x, y) = exp(-0.25*(x + y)) * sin(3*x^2 + 2*y) + 2.5*cos(7*x - 5*y)
    fun_trigo_2d = lambda x, y: (
        np.exp(-0.25 * (x + y)) * np.sin(3.0 * np.power(x, 2) + 2.0 * y)
        + 2.5 * np.cos(7.0 * x - 5.0 * y)
    )

    # 3. Calcule h(x, y) = 12 / cosh^2(15*(x - 0.4)) * exp(-8*(y - 0.6)^2) + 1.5*|sin(6*x + 4*y)|*cos(11*y)
    fun_bizzare_2d = lambda x, y: (
        12.0 / np.cosh(15.0 * (x - 0.4)) ** 2 * np.exp(-8.0 * np.power(y - 0.6, 2))
        + 1.5 * np.abs(np.sin(6.0 * x + 4.0 * y)) * np.cos(11.0 * y)
    )

    # Points sur [0, 1] en x (8 points) et en y (6 points)
    x = np.linspace(0.0, 1.0, 8)
    y = np.linspace(0.0, 1.0, 6)

    # Poids 1D associés à x et y
    wx = np.array([0.04, 0.10, 0.16, 0.20, 0.20, 0.16, 0.10, 0.04])
    wy = np.array([0.08, 0.17, 0.25, 0.25, 0.17, 0.08])

    X, Y = np.meshgrid(x, y, indexing="ij")

    # Test 1 : polynôme 2D
    V = fun_poly_2d(X, Y)
    sum_poly_naif = 0.0
    for i in range(len(wx)):
        for j in range(len(wy)):
            sum_poly_naif += wx[i] * wy[j] * V[i, j]

    sum_poly_pond = c1.weighted_sum_2d(V, wx, wy)
    self.assertAlmostEqual(float(sum_poly_naif), float(sum_poly_pond), delta=1e-10)

    # Test 2 : fonction trigonométrique / exponentielle 2D
    V = fun_trigo_2d(X, Y)
    sum_trigo_naif = 0.0
    for i in range(len(wx)):
        for j in range(len(wy)):
            sum_trigo_naif += wx[i] * wy[j] * V[i, j]

    sum_trigo_pond = c1.weighted_sum_2d(V, wx, wy)
    self.assertAlmostEqual(float(sum_trigo_naif), float(sum_trigo_pond), delta=1e-10)

    # Test 3 : fonction à pic + terme en valeur absolue 2D
    V = fun_bizzare_2d(X, Y)
    sum_bizzare_naif = 0.0
    for i in range(len(wx)):
        for j in range(len(wy)):
            sum_bizzare_naif += wx[i] * wy[j] * V[i, j]

    sum_bizzare_pond = c1.weighted_sum_2d(V, wx, wy)
    self.assertAlmostEqual(float(sum_bizzare_naif), float(sum_bizzare_pond), delta=1e-10)

    '''def test_shape_mismatch(self):
        """formes incompatibles -> erreur"""
        with self.assertRaises(ValueError):
            c1_weighted_sum.weighted_sum_1d(np.ones(5), np.ones(4))

        with self.assertRaises(ValueError):
            c1_weighted_sum.weighted_sum_2d(np.ones((4, 3)), np.ones(5), np.ones(3))


if __name__ == "__main__":
    unittest.main()
