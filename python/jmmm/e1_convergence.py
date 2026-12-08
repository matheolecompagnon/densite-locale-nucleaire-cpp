"""!
@file e1_convergence.py
@author à compléter (responsable de la tâche E1)
@brief Études de convergence pour la présentation.
@details Montre les ordres O(h), O(h^2), O(h^4) des méthodes de Newton-Cotes
         en traçant l'erreur en fonction du pas (log-log).
@date 2026-12-02
@copyright Copyright (c) 2026
"""
import numpy as np

from .aliases import Integrator2D


def convergence_table(op: str, integrator: Integrator2D,
                        sizes: list[tuple[int, int]]) -> np.ndarray:
    """!
    @brief Calcule l'observable op pour plusieurs tailles de grille
    @param op une de {"r", "z", "Q20"}
    @param integrator une des fonctions integrate_*_2d
    @param sizes liste des couples (n_r, n_z)
    @return np.ndarray une ligne par taille (n_r, n_z), avec l'observable
            calculée et l'écart à une référence (méthode la plus précise
            ou quadrature exacte)
    @note utile pour tracer l'erreur en fonction du pas et montrer les
          ordres de convergence O(h), O(h^2), O(h^4) en soutenance
    """
    raise NotImplementedError("E1 : convergence_table")
