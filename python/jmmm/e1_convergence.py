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
from . import o2_o3_observables as observables
from . import c2_newton_cotes as newton_cotes

## Boîte d'intégration : r_perp dans [0, R_MAX], z dans [-Z_MAX, Z_MAX].
## Assez grande pour que rho soit nulle au bord (voir O3 : <1> = 260 à 1e-5 près).
R_MAX = 12.0
Z_MAX = 20.0

## Grille de la référence : Simpson en (640, 1280). Son erreur est vers 1e-11,
## bien en dessous des erreurs mesurées sur les grilles plus grossières.
REF_SIZE = (640, 1280)

## Références déjà calculées (une par observable), pour ne pas refaire le calcul.
_references = {}


def _grille(n_r: int, n_z: int) -> tuple[np.ndarray, np.ndarray]:
    rs = np.linspace(0.0, R_MAX, n_r + 1)
    zs = np.linspace(-Z_MAX, Z_MAX, n_z + 1)
    return rs, zs


def reference(op: str) -> float:
    """!
    @brief Valeur de référence de l'observable op (Simpson sur la grille REF_SIZE)
    @param op une de {"r", "z", "Q20"}
    @return float
    """
    if op not in _references:
        rs, zs = _grille(*REF_SIZE)
        _references[op] = observables.compute_observable(op, rs, zs, newton_cotes.integrate_simpson_2d)
    return _references[op]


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
            colonnes : n_r, n_z, pas en r, valeur, |valeur - référence|
    @note utile pour tracer l'erreur en fonction du pas et montrer les
          ordres de convergence O(h), O(h^2), O(h^4) en soutenance
    """
    ref = reference(op)
    lignes = []
    for n_r, n_z in sizes:
        rs, zs = _grille(n_r, n_z)
        valeur = observables.compute_observable(op, rs, zs, integrator)
        lignes.append([n_r, n_z, rs[1] - rs[0], valeur, abs(valeur - ref)])
    return np.array(lignes)


def slope(table: np.ndarray) -> float:
    """!
    @brief Pente de log(erreur) en fonction de log(pas), par moindres carrés
    @param table tableau renvoyé par convergence_table
    @return float ordre de convergence mesuré
    """
    return float(np.polyfit(np.log(table[:, 2]), np.log(table[:, 4]), 1)[0])


def plot_convergence(op: str, sizes: list[tuple[int, int]], path: str) -> None:
    """!
    @brief Trace l'erreur en fonction du pas (log-log) pour les 4 méthodes et sauve la figure
    @param op une de {"r", "z", "Q20"}
    @param sizes liste des couples (n_r, n_z)
    @param path fichier image de sortie (par exemple pres/images/convergence_r.png)
    """
    import matplotlib.pyplot as plt  # seulement ici : les tests n'en ont pas besoin

    methodes = [
        ("rectangles à gauche", newton_cotes.integrate_left_rectangle_2d, "o-"),
        ("point milieu", newton_cotes.integrate_midpoint_2d, "s-"),
        ("trapèzes", newton_cotes.integrate_trapezoid_2d, "x--"),
        ("Simpson", newton_cotes.integrate_simpson_2d, "^-"),
    ]
    # styles différents : pour Q20, gauche et trapèzes tombent l'une sur l'autre
    for nom, integ, style in methodes:
        t = convergence_table(op, integ, sizes)
        plt.loglog(t[:, 2], t[:, 4], style, label=f"{nom} (pente {slope(t):.2f})")

    plt.xlabel("pas en r (fm)")
    plt.ylabel(f"|<{op}> - référence|")
    plt.title(f"Convergence de <{op}>")
    plt.legend()
    plt.grid(True, which="both", alpha=0.3)
    plt.savefig(path, dpi=150)
    plt.close()


if __name__ == "__main__":
    # depuis la racine du dépôt : python3 -m jmmm.e1_convergence (avec python/ dans le PYTHONPATH)
    tailles = [(40, 80), (80, 160), (160, 320)]
    for nom_op in ("r", "Q20"):
        plot_convergence(nom_op, tailles, f"pres/images/convergence_{nom_op}.png")
