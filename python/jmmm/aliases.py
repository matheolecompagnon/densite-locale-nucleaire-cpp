"""!
@file aliases.py
@author Équipe jmmm (MR squelette)
@brief Alias de types partagés par tous les modules.
@details Nommé aliases.py (et non types.py) pour ne pas masquer le module
         standard types. Fichier commun : ne le modifier qu'après
         accord de l'équipe, car tous les modules en dépendent.
@date 2026-12-02
@copyright Copyright (c) 2026
"""
from typing import Callable

import numpy as np

## Évaluateur 1D : reçoit un tableau de points, renvoie le tableau des valeurs.
Function1D = Callable[[np.ndarray], np.ndarray]

## Évaluateur de grille : f(xs, ys) renvoie la matrice (len(xs), len(ys))
## des valeurs f(x_i, y_j).
Function2D = Callable[[np.ndarray, np.ndarray], np.ndarray]

## Intégrateur 2D : integrator(f, xs, ys) renvoie l'intégrale double (float).
## Les fonctions integrate_*_2d de c2_newton_cotes.py ont cette signature.
Integrator2D = Callable[[Function2D, np.ndarray, np.ndarray], float]
