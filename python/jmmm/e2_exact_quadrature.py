"""!
@file e2_exact_quadrature.py
@author à compléter (responsable de la tâche E2)
@brief Quadrature exacte : décomposition terme à terme sur les polynômes
       d'Hermite (en z) et de Laguerre généralisés (en r_perp).
@details À spécifier après le calcul papier (changements de variable
         x = z / b_z et eta = r_perp^2 / b_perp^2) et validation par
         l'enseignant. Seul m_a = m_b contribue.
@date 2026-12-02
@copyright Copyright (c) 2026
"""
import numpy as np

from . import o1_nucleus as nucleus


def compute_overlap_exact(basis: "nucleus.ds.Basis", a: int, b: int, n_points: int) -> float:
    """!
    @brief Calcule S_(a b) par quadrature de Gauss-Hermite x Gauss-Laguerre généralisée
    @param basis base du binding
    @param a indice linéaire du premier état
    @param b indice linéaire du second état
    @param n_points nombre de noeuds par axe
    @return float S_(a b)
    @post égal à delta_(a b) à la précision machine si n_points est suffisant
    @note signature provisoire, à figer après le calcul papier
    """
    raise NotImplementedError("E2 : compute_overlap_exact")
