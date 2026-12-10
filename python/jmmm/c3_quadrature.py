"""!
@file c3_quadrature.py
@author à compléter (responsable de la tâche C3)
@brief Quadratures gaussiennes 1D et produit 2D.
@details integral_a^b omega(x) g(x) dx ~ sum_i w_i g(x_i). Noeuds et poids
         récupérés de numpy.polynomial (leggauss, laggauss, hermgauss).
         Les w_i encodent déjà la mesure (intervalle, omega) : aucun facteur
         de pas ne s'ajoute, contrairement aux Newton-Cotes.
@date 2026-12-02
@copyright Copyright (c) 2026
"""
import numpy as np

from .c1_weighted_sum import weighted_sum_1d, weighted_sum_2d
from .aliases import Function1D, Function2D


def quadrature_1d(g: Function1D, xs: np.ndarray, ws: np.ndarray) -> float:
    """!
    @brief Quadrature générale : integral_a^b omega(x) g(x) dx ~ sum_i w_i g(x_i)
    @param g évaluateur 1D, évalué en bloc sur xs
    @param xs positions (noeuds), shape (n,)
    @param ws poids, shape (n,)
    @return float sum_i ws[i] * g(xs[i])
    @pre len(xs) == len(ws) > 0 ; les ws correspondent bien aux xs
         (même famille de polynômes, même intervalle, même omega)
    @details xs et ws sont fournis à l'avance (tabulés, calculés par un
             algorithme dédié, ou récupérés de numpy.polynomial) ; appelle
             weighted_sum_1d(g(xs), ws)
    """
    xs_arr = np.asarray(xs, dtype=float)
    ws_arr = np.asarray(ws, dtype=float)

    if xs_arr.ndim != 1 or ws_arr.ndim != 1 or len(xs_arr) == 0 or len(xs_arr) != len(ws_arr):
        raise ValueError(
            "xs et ws doivent être des vecteurs 1D non vides de même longueur."
        )

    # Évalue g en bloc sur les noeuds xs puis calcule sum_i ws[i] * g(xs[i])
    vals = np.asarray(g(xs_arr), dtype=float)
    return weighted_sum_1d(vals, ws_arr)


def quadrature_2d(
    g: Function2D,
    xs: np.ndarray,
    ws: np.ndarray,
    ys: np.ndarray,
    wys: np.ndarray,
) -> float:
    """!
    @brief Quadrature produit (produit tensoriel des deux quadratures 1D) :
           integral integral omega_x(x) omega_y(y) g(x, y) ~ sum_(i,j) ws[i] wys[j] g(x_i, y_j)
    @param g évaluateur de grille : g(xs, ys) renvoie la matrice
             (len(xs), len(ys)) des valeurs aux noeuds
    @param xs noeuds de l'axe x
    @param ws poids de l'axe x
    @param ys noeuds de l'axe y
    @param wys poids de l'axe y
    @return float sum_(i, j) ws[i] * wys[j] * g(x_i, y_j)
    @pre mêmes préconditions que quadrature_1d sur chaque axe
    @post erreur de quadrature nulle si g est polynomiale de degré <= 2 n_x - 1
          en x et <= 2 n_y - 1 en y (n_x = len(xs), etc.)
    @details appelle weighted_sum_2d(g(xs, ys), ws, wys)
    """
    xs_arr = np.asarray(xs, dtype=float)
    ws_arr = np.asarray(ws, dtype=float)
    ys_arr = np.asarray(ys, dtype=float)
    wys_arr = np.asarray(wys, dtype=float)

    if xs_arr.ndim != 1 or ws_arr.ndim != 1 or len(xs_arr) == 0 or len(xs_arr) != len(ws_arr):
        raise ValueError(
            "xs et ws doivent être des vecteurs 1D non vides de même longueur."
        )
    if ys_arr.ndim != 1 or wys_arr.ndim != 1 or len(ys_arr) == 0 or len(ys_arr) != len(wys_arr):
        raise ValueError(
            "ys et wys doivent être des vecteurs 1D non vides de même longueur."
        )

    # g(xs, ys) renvoie directement la matrice de forme (len(xs), len(ys))
    V = np.asarray(g(xs_arr, ys_arr), dtype=float)
    return weighted_sum_2d(V, ws_arr, wys_arr)