"""!
@file o4_overlap.py
@author à compléter (responsable de la tâche O4)
@brief Matrice de recouvrement S_(a b) = <psi_a | psi_b> et test d'orthonormalité.
@details S doit être proche de l'identité.
         La méthode d'intégration est passée en paramètre (Integrator2D).
@date 2026-12-02
@copyright Copyright (c) 2026
"""
import numpy as np

from . import o1_nucleus as nucleus
from .aliases import Integrator2D


def compute_overlap(basis: "nucleus.ds.Basis", a: int, b: int, rs: np.ndarray, zs: np.ndarray,
               integrator: Integrator2D) -> float:
    """!
    @brief Calcule S_(a b) = <psi_a | psi_b> pour un couple (a, b) d'indices linéaires
    @param basis base du binding
    @param a indice linéaire du premier état
    @param b indice linéaire du second état
    @param rs subdivision régulière de [r_min, r_max]
    @param zs subdivision régulière de [z_min, z_max]
    @param integrator une des fonctions integrate_*_2d
    @return float approximation de S_(a b)
    @pre 0 <= a, b < nb de lignes / colonnes de rho.arma ; rs, zs réguliers ;
         précondition de parité si integrator est la version Simpson
    @post S_(a b) proche de delta_(a b)
    @details construit l'évaluateur f(xs, ys) = np.outer(R_a(xs) * R_b(xs),
             Z_a(ys) * Z_b(ys)) (via nucleus.index_to_triplet puis basis.zPart / basis.rPart),
             inclut le facteur delta_(m_a, m_b), puis appelle integrator(f, rs, zs)
    @note facteur exact 2*pi*delta_(m_a, m_b), puis intégrale double en
          (r_perp, z). La formule 2D ne s'applique pas telle quelle si m_a != m_b.
    """
    raise NotImplementedError("O4 : compute_overlap")


def check_orthonormality(basis: "nucleus.ds.Basis", rs: np.ndarray, zs: np.ndarray,
                            integrator: Integrator2D, tol: float = 1e-6,
                            indices: list[int] | None = None) -> dict:
    """!
    @brief Vérifie que S_(a b) ~ delta_(a b) sur un sous-ensemble d'indices
    @param basis base du binding
    @param rs subdivision régulière de [r_min, r_max]
    @param zs subdivision régulière de [z_min, z_max]
    @param integrator une des fonctions integrate_*_2d
    @param tol tolérance sur |S_(a b) - delta_(a b)|
    @param indices indices à tester (les 374 par défaut)
    @return dict {"max_err": float, "argmax": (a, b)}
    """
    raise NotImplementedError("O4 : check_orthonormality")
