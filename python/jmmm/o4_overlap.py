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
    m_a, n_a, nz_a = nucleus.index_to_triplet(basis, a)
    m_b, n_b, nz_b = nucleus.index_to_triplet(basis, b)

    # l'intégrale sur theta donne 2 pi si m_a == m_b, et 0 sinon
    if m_a != m_b:
        return 0.0

    def f(xs: np.ndarray, ys: np.ndarray) -> np.ndarray:
        # partie en r_perp (avec le r_perp du jacobien) et partie en z
        partie_r = basis.rPart(xs, m_a, n_a) * basis.rPart(xs, m_b, n_b) * xs
        partie_z = basis.zPart(ys, nz_a) * basis.zPart(ys, nz_b)
        return np.outer(partie_r, partie_z)

    return 2.0 * np.pi * integrator(f, rs, zs)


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
    @return dict {"max_err": float, "argmax": (a, b), "ok": max_err < tol}
    """
    if indices is None:
        indices = list(range(374))

    max_err = -1.0
    argmax = None
    for a in indices:
        for b in indices:
            attendu = 1.0 if a == b else 0.0
            err = abs(compute_overlap(basis, a, b, rs, zs, integrator) - attendu)
            if err > max_err:
                max_err = err
                argmax = (a, b)

    return {"max_err": max_err, "argmax": argmax, "ok": max_err < tol}
