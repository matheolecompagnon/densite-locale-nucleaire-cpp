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
    @details
      En z, avec x = z / b_z :
        int Z_a Z_b dz = b_z int e^(-x^2) [Z_a Z_b e^(x^2)] dx
        et Z_a Z_b e^(x^2) est un polynôme (H_nza H_nzb) de degré nz_a + nz_b
        -> Gauss-Hermite exact si n_points >= (nz_a + nz_b + 1) / 2.
      En r_perp, avec eta = r^2 / b_perp^2 (donc r dr = b_perp^2 / 2 d eta) :
        int R_a R_b r dr = b_perp^2 / 2 int e^(-eta) [R_a R_b e^eta] d eta
        et R_a R_b e^eta est un polynôme (eta^|m| L_na L_nb) de degré |m| + n_a + n_b
        -> Gauss-Laguerre exact si n_points >= (|m| + n_a + n_b + 1) / 2.
      Dans la base du projet (n_z <= 17, |m| + 2n <= 13), n_points = 18 suffit.
    """
    m_a, n_a, nz_a = nucleus.index_to_triplet(basis, a)
    m_b, n_b, nz_b = nucleus.index_to_triplet(basis, b)

    # l'intégrale sur theta donne 2 pi si m_a == m_b, et 0 sinon
    if m_a != m_b:
        return 0.0

    # partie en z : Gauss-Hermite, poids e^(-x^2) sur R
    x, wx = np.polynomial.hermite.hermgauss(n_points)
    z = nucleus.BZ * x
    g_z = basis.zPart(z, nz_a) * basis.zPart(z, nz_b) * np.exp(x**2)
    integrale_z = nucleus.BZ * np.sum(wx * g_z)

    # partie en r_perp : Gauss-Laguerre, poids e^(-eta) sur [0, +inf[
    eta, weta = np.polynomial.laguerre.laggauss(n_points)
    r = nucleus.BR * np.sqrt(eta)
    g_r = basis.rPart(r, m_a, n_a) * basis.rPart(r, m_b, n_b) * np.exp(eta)
    integrale_r = nucleus.BR**2 / 2.0 * np.sum(weta * g_r)

    return 2.0 * np.pi * integrale_r * integrale_z
