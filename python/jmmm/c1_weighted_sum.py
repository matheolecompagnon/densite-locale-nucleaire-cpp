"""!
@file c1_weighted_sum.py
@author à compléter (responsable de la tâche C1)
@brief Sommes pondérées 1D et 2D, utilisées par toutes les méthodes d'intégration.
@details Toutes nos règles (Newton-Cotes composites et quadratures gaussiennes
         produit) s'écrivent sum_i w_i f(x_i) en 1D et sum_(i,j) wx[i] wy[j] V[i, j]
         en 2D.
@date 2026-12-02
@copyright Copyright (c) 2026
"""
import numpy as np


# 1D : produit scalaire.

def weighted_sum_1d(v: np.ndarray, w: np.ndarray) -> float:
    """!
    @brief Somme pondérée 1D
    @param v valeurs de la fonction aux noeuds
    @param w poids associés aux noeuds
    @return float sum_i w[i] * v[i]
    @pre v.shape == w.shape
    @details np.dot(w, v)
    """
    v_arr = np.asarray(v)
    w_arr = np.asarray(w)
    if v_arr.shape != w_arr.shape:
        raise ValueError(
            f"Formes incompatibles pour weighted_sum_1d : v.shape={v_arr.shape} != w.shape={w_arr.shape}"
        )
    return float(np.dot(w_arr, v_arr))


# 2D : toutes les règles sont des règles produit, pas besoin de construire
# la matrice des poids W = np.outer(wx, wy).

def weighted_sum_2d(V: np.ndarray, wx: np.ndarray, wy: np.ndarray) -> float:
    """!
    @brief Somme pondérée 2D séparable
    @param V valeurs aux noeuds, V[i, j] = f(x_i, y_j)
    @param wx poids de l'axe x
    @param wy poids de l'axe y
    @return float sum_(i, j) wx[i] * wy[j] * V[i, j]
    @pre V.shape == (len(wx), len(wy)) ; les w contiennent déjà les
         volumes (poids du schéma * les pas, ou la mesure pour une
         quadrature gaussienne)
    @details wx @ V @ wy, sans construire la matrice des poids
             de taille (len(wx), len(wy))
    """
    V_arr = np.asarray(V)
    wx_arr = np.asarray(wx)
    wy_arr = np.asarray(wy)

    if wx_arr.ndim != 1 or wy_arr.ndim != 1:
        raise ValueError(
            f"wx et wy doivent être 1D : wx.ndim={wx_arr.ndim}, wy.ndim={wy_arr.ndim}"
        )

    expected_shape = (len(wx_arr), len(wy_arr))
    if V_arr.shape != expected_shape:
        raise ValueError(
            f"Forme incompatible pour weighted_sum_2d : V.shape={V_arr.shape} != {expected_shape}"
        )

    return float(wx_arr @ V_arr @ wy_arr)