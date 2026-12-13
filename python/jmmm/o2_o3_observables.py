"""!
@file o2_o3_observables.py
@author à compléter (responsable des tâches O2 et O3)
@brief Noyaux des observables et calcul de r_perp, z et Q20 par intégration.
@details valeur moyenne de X = 2 pi integral integral noyau(r_perp, z) rho(r_perp, z) dr_perp dz,
         rho étant fournie par nucleus.rho (binding rho_ultimate, boîte noire).
         La méthode d'intégration est passée en paramètre (Integrator2D) :
         ce module n'importe pas c2_newton_cotes.
@date 2026-12-02
@copyright Copyright (c) 2026
"""
import numpy as np

from . import o1_nucleus as nucleus
from .aliases import Function2D, Integrator2D


def observable_kernel(op: str) -> Function2D:
    """!
    @brief Fabrique l'évaluateur de grille du noyau de l'observable demandée
           (sans le facteur 2*pi)
    @param op nom de l'observable :
              "r"   -> (xs, ys) -> r_perp^2
              "z"   -> (xs, ys) -> z * r_perp
              "Q20" -> (xs, ys) -> (1/4) sqrt(5/pi) * (2 z^2 - r_perp^2) * r_perp
    @return Function2D f(xs, ys) -> np.ndarray de forme (len(xs), len(ys))
            dont les valeurs sont le noyau demandé
    @pre op dans {"r", "z", "Q20"}
    @details vectorisée (pas de boucle Python) ; le résultat est directement
             composable avec l'évaluateur de rho (produit terme à terme)
    """
    if op not in ("r", "z", "Q20"):
        raise ValueError(f"opérateur inconnu : {op!r} (attendu : 'r', 'z' ou 'Q20')")

    def kernel(xs: np.ndarray, ys: np.ndarray) -> np.ndarray:
        # R[i, j] = xs[i] (r_perp), Z[i, j] = ys[j] (z)
        R, Z = np.meshgrid(xs, ys, indexing="ij")
        if op == "r":
            return R * R
        if op == "z":
            return Z * R
        return 0.25 * np.sqrt(5.0 / np.pi) * (2.0 * Z**2 - R**2) * R

    return kernel


def compute_observable(op: str, rs: np.ndarray, zs: np.ndarray,
                        integrator: Integrator2D,
                        rho_path: str = nucleus.RHO_PATH) -> float:
    """!
    @brief Calcule la valeur moyenne de l'observable op par intégration numérique (sans HO repr)
    @param op une de {"r", "z", "Q20"}
    @param rs subdivision régulière de [r_min, r_max]
    @param zs subdivision régulière de [z_min, z_max]
    @param integrator une des fonctions integrate_*_2d, par exemple
                     compute_observable(..., integrate_simpson_2d)
    @param rho_path chemin du fichier de la matrice densité
    @return float approximation de 2 * pi * integral integral noyau . rho,
            avec l'erreur de la méthode choisie
    @pre rs, zs réguliers ; si integrator est la version Simpson : n_r et n_z
         pairs ; exécution depuis la racine du dépôt (chemin relatif du
         fichier rho)
    @details construit l'évaluateur f(xs, ys) = observable_kernel(op)(xs, ys)
             * nucleus.rho(xs, ys), puis appelle integrator(f, rs, zs) ; le
             binding est donc appelé sur les axes que la méthode demande
             (points de la grille ou milieux)
    """
    kernel = observable_kernel(op)

    def f(xs: np.ndarray, ys: np.ndarray) -> np.ndarray:
        return kernel(xs, ys) * nucleus.rho(xs, ys)

    return 2.0 * np.pi * integrator(f, rs, zs)
