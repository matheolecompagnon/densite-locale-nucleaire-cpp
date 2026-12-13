#!/usr/bin/env python3
"""!
@file test_c2_newton_cotes.py
@author à compléter (responsable de la tâche C2)
@brief Tests unitaires de python/jmmm/c2_newton_cotes.py : à faire passer pour la MR C2.
@details Lancement depuis la racine du dépôt : python3 tests/python/test_c2_newton_cotes.py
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

from jmmm import c2_newton_cotes as newton_cotes  # noqa: E402

N_ITERATION = 8


class TestNewtonCotes(unittest.TestCase):

    def test_exactness_left_rectangle(self):
        """exacte pour les polynômes de degré 0"""

        # 1. Calcule P(x) = 8
        fun_const = lambda x: np.full_like(x, 8.0)

        # 2. Calcule P(x) = x^8 - 4x^2 - 3x + 2
        fun_poly = lambda x: np.power(x, 8) - 4 * np.power(x, 2) - 3 * x + 2.0

        # 3. Calcule f(t) = exp(-0.35*t) * sin(3*t^2 + 0.5) + 4*cos(12*t)
        fun_trigo = lambda t: np.exp(-0.35 * t) * np.sin(3 * np.power(t, 2) + 0.5) + 4 * np.cos(12 * t)

        
        delta = 1e-3

        n_points = int(round(1.0 / delta)) + 1
        grille = np.linspace(0.0, 1.0, n_points)

        fun_w = lambda i: 1.0 if i < n_points - 1 else 0.0

        w = np.array([delta * fun_w(i) for i in range(n_points)])

        int_const_naif = 0.0
        for i in range(n_points):
            int_const_naif += fun_const(grille[i]) * w[i]

        int_const = newton_cotes.integrate_left_rectangle_1d(fun_const, grille)

        self.assertAlmostEqual(float(int_const_naif), float(int_const), delta=1e-6)
      
        self.assertAlmostEqual(float(int_const), 8.0, delta=1e-12)

        int_poly_naif = 0.0
        for i in range(n_points):
            int_poly_naif += fun_poly(grille[i]) * w[i]

        int_poly = newton_cotes.integrate_left_rectangle_1d(fun_poly, grille)

        self.assertAlmostEqual(float(int_poly_naif), float(int_poly), delta=1e-6)

        int_trigo_naif = 0.0
        for i in range(n_points):
            int_trigo_naif += fun_trigo(grille[i]) * w[i]

        int_trigo = newton_cotes.integrate_left_rectangle_1d(fun_trigo, grille)

        self.assertAlmostEqual(float(int_trigo_naif), float(int_trigo), delta=1e-6)

    def test_exactness_midpoint_trapezoid(self):
        """exacte pour les polynômes de degré 1"""

        # 1. Calcule P(x) = 2*x + 7 -> Q tel que Q' = P peut être 2 * x^2/2 + 7*x = x² + 7x intégré sur [0;1] vaux 8
        fun_deg1 = lambda x: 2 * x + 7.0

        # 2. Calcule P(x) = x^8 - 4x^2 - 3x + 2
        fun_poly = lambda x: np.power(x, 8) - 4 * np.power(x, 2) - 3 * x + 2.0

        # 3. Calcule f(t) = exp(-0.35*t) * sin(3*t^2 + 0.5) + 4*cos(12*t)
        fun_trigo = lambda t: np.exp(-0.35 * t) * np.sin(3 * np.power(t, 2) + 0.5) + 4 * np.cos(12 * t)

       
        delta = 1e-3

        n_points = int(round(1.0 / delta)) + 1
        grille = np.linspace(0.0, 1.0, n_points)

        # --- Partie Trapèzes ---
        fun_w = lambda i: 1.0 if 0 < i < n_points - 1 else 0.5

        w = np.array([delta * fun_w(i) for i in range(n_points)])

        int_deg1_naif = 0.0
        for i in range(n_points):
            int_deg1_naif += fun_deg1(grille[i]) * w[i]

        int_deg1 = newton_cotes.integrate_trapezoid_1d(fun_deg1, grille)

        self.assertAlmostEqual(float(int_deg1_naif), float(int_deg1), delta=1e-6)
        self.assertAlmostEqual(float(int_deg1), 8.0, delta=1e-6)

        int_poly_naif = 0.0
        for i in range(n_points):
            int_poly_naif += fun_poly(grille[i]) * w[i]

        int_poly = newton_cotes.integrate_trapezoid_1d(fun_poly, grille)

        self.assertAlmostEqual(float(int_poly_naif), float(int_poly), delta=1e-6)

        int_trigo_naif = 0.0
        for i in range(n_points):
            int_trigo_naif += fun_trigo(grille[i]) * w[i]

        int_trigo = newton_cotes.integrate_trapezoid_1d(fun_trigo, grille)

        self.assertAlmostEqual(float(int_trigo_naif), float(int_trigo), delta=1e-6)

        
        midpoints = 0.5 * (grille[:-1] + grille[1:])
        int_deg1_mid_naif = float(np.sum(fun_deg1(midpoints)) * delta)
        int_deg1_mid = newton_cotes.integrate_midpoint_1d(fun_deg1, grille)
        self.assertAlmostEqual(int_deg1_mid_naif, float(int_deg1_mid), delta=1e-6)
        self.assertAlmostEqual(float(int_deg1_mid), 8.0, delta=1e-6)

        int_poly_mid_naif = float(np.sum(fun_poly(midpoints)) * delta)
        int_poly_mid = newton_cotes.integrate_midpoint_1d(fun_poly, grille)
        self.assertAlmostEqual(int_poly_mid_naif, float(int_poly_mid), delta=1e-6)

        int_trigo_mid_naif = float(np.sum(fun_trigo(midpoints)) * delta)
        int_trigo_mid = newton_cotes.integrate_midpoint_1d(fun_trigo, grille)
        self.assertAlmostEqual(int_trigo_mid_naif, float(int_trigo_mid), delta=1e-6)

    def test_exactness_simpson(self):
        """exacte pour les polynômes de degré 3"""

        # 1. Calcule P(x) = 4x³ + 2x + 6 dont l'integral de 0 à 1 vaut aussi 8.0
        fun_deg3 = lambda x: 4 * np.power(x, 3) + 2 * x + 6.0

        # 2. Calcule P(x) = x^8 - 4x^2 - 3x + 2
        fun_poly = lambda x: np.power(x, 8) - 4 * np.power(x, 2) - 3 * x + 2.0

        # 3. Calcule f(t) = exp(-0.35*t) * sin(3*t^2 + 0.5) + 4*cos(12*t)
        fun_trigo = lambda t: np.exp(-0.35 * t) * np.sin(3 * np.power(t, 2) + 0.5) + 4 * np.cos(12 * t)

        
        delta = 1e-3

        n_intervals = int(round(1.0 / delta))
        if n_intervals % 2 == 1:
            n_intervals += 1
        n_points = n_intervals + 1
        grille = np.linspace(0.0, 1.0, n_points)
        
        h_simpson = (grille[-1] - grille[0]) / n_intervals

        fun_w = lambda i: (2.0 / 3.0 * np.power(2, i % 2)) if 0 < i < n_points - 1 else 1.0 / 3.0

        
        w = np.array([h_simpson * fun_w(i) for i in range(n_points)])

        int_deg3_naif = 0.0
        for i in range(n_points):
            int_deg3_naif += fun_deg3(grille[i]) * w[i]

        int_deg3 = newton_cotes.integrate_simpson_1d(fun_deg3, grille)

        self.assertAlmostEqual(float(int_deg3_naif), float(int_deg3), delta=1e-6)
        self.assertAlmostEqual(float(int_deg3), 8.0, delta=1e-6)

        int_poly_naif = 0.0
        for i in range(n_points):
            int_poly_naif += fun_poly(grille[i]) * w[i]

        int_poly = newton_cotes.integrate_simpson_1d(fun_poly, grille)

        self.assertAlmostEqual(float(int_poly_naif), float(int_poly), delta=1e-6)

        int_trigo_naif = 0.0
        for i in range(n_points):
            int_trigo_naif += fun_trigo(grille[i]) * w[i]

        int_trigo = newton_cotes.integrate_simpson_1d(fun_trigo, grille)

        self.assertAlmostEqual(float(int_trigo_naif), float(int_trigo), delta=1e-6)

    def test_left_rectangle_error_x_plus_y(self):
        """f = x + y sur [0,1]^2 : erreur exactement Delta_x"""

        f = lambda x, y: np.add.outer(x, y)  # matrice x_i + y_j
        exact = 1.0

        n_points = 101
        grille = np.linspace(0.0, 1.0, n_points)
        delta_x = grille[1] - grille[0]

        approx = newton_cotes.integrate_left_rectangle_2d(f, grille, grille)
        erreur = exact - float(approx)

        
        self.assertAlmostEqual(erreur, float(delta_x), delta=1e-11)

    def test_simpson_odd_n(self):
        """Simpson avec n impair -> erreur"""

        f = lambda x: np.power(x, 2)
        grille_impair = np.linspace(0.0, 1.0, 4)

        with self.assertRaises(ValueError):
            newton_cotes.integrate_simpson_1d(f, grille_impair)

    def test_convergence_orders(self):
        """pentes log-log ~ 1 / 2 / 2 / 4"""

        f = lambda x: np.exp(x)  # intégrale sur [0, 1] vaut exp(1) - 1
        exact = np.exp(1.0) - 1.0

        methode_int = [
            newton_cotes.integrate_left_rectangle_1d,
            newton_cotes.integrate_midpoint_1d,
            newton_cotes.integrate_trapezoid_1d,
            newton_cotes.integrate_simpson_1d
        ]
        expected_orders = [1, 2, 2, 4]

        
        n_intervals_list = [4, 8, 16, 32, 64, 128]
        pentes = []

        for integrateur in methode_int:
            E = []
            hrs = []

            
            for n_intervals in n_intervals_list:
                n_points = n_intervals + 1
                grille = np.linspace(0.0, 1.0, n_points)
                h_rel = grille[1] - grille[0]

                approx = integrateur(f, grille)
                err = abs(exact - float(approx))

                if err > 1e-13:
                    E.append(err)
                    hrs.append(h_rel)

            E = np.array(E)
            hrs = np.array(hrs)
            pente, _ = np.polyfit(np.log(hrs), np.log(E), 1)
            pentes.append(float(pente))

        for pente, attendu in zip(pentes, expected_orders):
           
            self.assertAlmostEqual(pente, attendu, delta=1e-1)

    def test_1d_2d_consistency(self):
        """f(x, y) = g(x) h(y) : intégrale 2D = produit des intégrales 1D"""

        g = lambda x: np.exp(-0.3 * x) * np.cos(2.0 * x) + 1.0
        h = lambda y: np.sin(3.0 * y) + 0.5 * np.power(y, 2)
        f_2d = lambda x, y: np.outer(g(x), h(y))  # matrice g(x_i) h(y_j)

        # Nombre pair d'intervalles (len(xs) - 1 et len(ys) - 1 pairs) pour Simpson
        
        n_x = 200
        n_y = 300
        xs = np.linspace(0.0, 1.0, n_x + 1)
        ys = np.linspace(-1.0, 1.0, n_y + 1)

        methodes = [
            (newton_cotes.integrate_left_rectangle_1d, newton_cotes.integrate_left_rectangle_2d),
            (newton_cotes.integrate_midpoint_1d, newton_cotes.integrate_midpoint_2d),
            (newton_cotes.integrate_trapezoid_1d, newton_cotes.integrate_trapezoid_2d),
            (newton_cotes.integrate_simpson_1d, newton_cotes.integrate_simpson_2d),
        ]

        for methode_1d, methode_2d in methodes:
            int_1d_x = float(methode_1d(g, xs))
            int_1d_y = float(methode_1d(h, ys))
            prod_1d = int_1d_x * int_1d_y

            int_2d = float(methode_2d(f_2d, xs, ys))

            
            self.assertAlmostEqual(int_2d, prod_1d, delta=1e-11)


if __name__ == "__main__":
    unittest.main()