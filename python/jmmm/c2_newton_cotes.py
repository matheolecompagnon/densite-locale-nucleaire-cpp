"""!
@file c2_newton_cotes.py
@author à compléter (responsable de la tâche C2)
@brief Intégration par Newton-Cotes composite : rectangles (gauche, milieu),
       trapèzes, Simpson, en 1D et en 2D.
@details Une fonction par méthode. Chaque integrate_* construit ses noeuds
         d'évaluation et ses poids par axe, appelle f une seule fois, puis
         délègue à weighted_sum_1d / weighted_sum_2d.
         Poids par axe (Delta = pas de la subdivision) :
         - gauche   : Delta partout, 0 au dernier point ;
         - milieu   : noeuds décalés d'un demi-pas, Delta partout ;
         - trapèzes : Delta/2, Delta, ..., Delta, Delta/2 ;
         - Simpson  : (Delta/3) * (1, 4, 2, ..., 4, 1), n_x pair.
         Préconditions communes : xs, ys subdivisions régulières croissantes
         (n_x et n_y intervalles) ; f(xs, ys) renvoie un np.ndarray de forme
         (len(xs), len(ys)).
@date 2026-12-02
@copyright Copyright (c) 2026
"""
import numpy as np

from .c1_weighted_sum import weighted_sum_1d, weighted_sum_2d
from .aliases import Function1D, Function2D


#helper interne pour valider une subdivision régulière croissante et retourner le pas
def _pas_regulier(axe: np.ndarray, nom: str) -> float:
    if axe.ndim != 1 or len(axe) < 2:
        raise ValueError(f"{nom} doit être un tableau 1D d'au moins 2 points.")
    diffs = np.diff(axe)
    if np.any(diffs <= 0.0):
        raise ValueError(f"{nom} doit être strictement croissant.")
    pas = float(diffs[0])
    if not np.allclose(diffs, pas, rtol=1e-12, atol=1e-14):
        raise ValueError(f"{nom} doit être une subdivision régulière.")
    return pas


# helper interne pour garantir que l'évaluation de f a la forme attendue (évite qu'un scalaire passe ou échoue sans message clair)
def _evaluer_forme(valeurs, forme_attendue: tuple[int, ...], nom_f: str = "f") -> np.ndarray:
    arr = np.asarray(valeurs, dtype=float)
    if arr.shape != forme_attendue:
        raise ValueError(
            f"{nom_f} doit renvoyer un tableau de forme {forme_attendue}, reçu {arr.shape}."
        )
    return arr




def integrate_left_rectangle_2d(f, xs: np.ndarray, ys: np.ndarray) -> float:
    """!
    @brief Intégrale double par la méthode des rectangles à gauche
    @param f évaluateur de grille
    @param xs subdivision régulière de l'axe x (n_x intervalles)
    @param ys subdivision régulière de l'axe y (n_y intervalles)
    @return float approximation de l'intégrale double
    @post erreur en O(Delta_x + Delta_y)
    @details évalue f sur les points (x_i, y_j) avec i < n_x et j < n_y
             (le dernier point de chaque axe a un poids nul)
    """
    xs_arr = np.asarray(xs, dtype=float)
    ys_arr = np.asarray(ys, dtype=float)

    nb_x = len(xs_arr)
    nb_y = len(ys_arr)
    n_x = nb_x - 1
    n_y = nb_y - 1

    #validation de la régularité et de l'ordre croissant des subdivisions xs et ys
    dx = _pas_regulier(xs_arr, "xs")
    dy = _pas_regulier(ys_arr, "ys")

    R, Z = np.meshgrid(xs_arr, ys_arr, indexing="ij")
    #vérification explicite de la forme (nb_x, nb_y) retournée par f
    V = _evaluer_forme(f(R, Z), (nb_x, nb_y))

    wx = np.array([dx if i < n_x else 0.0 for i in range(nb_x)], dtype=float)
    wy = np.array([dy if j < n_y else 0.0 for j in range(nb_y)], dtype=float)

    return weighted_sum_2d(V, wx, wy)


def integrate_midpoint_2d(f, xs: np.ndarray, ys: np.ndarray) -> float:
    """!
    @brief Intégrale double par la méthode des rectangles au point milieu
    @param f évaluateur de grille
    @param xs subdivision régulière de l'axe x (n_x intervalles)
    @param ys subdivision régulière de l'axe y (n_y intervalles)
    @return float approximation de l'intégrale double
    @post erreur en O(Delta_x^2 + Delta_y^2)
    @details évalue f aux milieux des pavés (grille n_x * n_y de milieux,
             tous de poids Delta_x . Delta_y)
    """
    xs_arr = np.asarray(xs, dtype=float)
    ys_arr = np.asarray(ys, dtype=float)

    n_x = len(xs_arr) - 1
    n_y = len(ys_arr) - 1

    #validation de la régularité et de l'ordre croissant des subdivisions xs et ys
    dx = _pas_regulier(xs_arr, "xs")
    dy = _pas_regulier(ys_arr, "ys")

    mid_x = 0.5 * (xs_arr[:-1] + xs_arr[1:])
    mid_y = 0.5 * (ys_arr[:-1] + ys_arr[1:])

    R_mid, Z_mid = np.meshgrid(mid_x, mid_y, indexing="ij")
    #vérification explicite de la forme (n_x, n_y) retournée par f sur la grille des milieux
    V = _evaluer_forme(f(R_mid, Z_mid), (n_x, n_y))

    wx = np.full(n_x, dx, dtype=float)
    wy = np.full(n_y, dy, dtype=float)

    return weighted_sum_2d(V, wx, wy)


def integrate_trapezoid_2d(f, xs: np.ndarray, ys: np.ndarray) -> float:
    """!
    @brief Intégrale double par la méthode des trapèzes
    @param f évaluateur de grille
    @param xs subdivision régulière de l'axe x (n_x intervalles)
    @param ys subdivision régulière de l'axe y (n_y intervalles)
    @return float approximation de l'intégrale double
    @post erreur en O(Delta_x^2 + Delta_y^2)
    @details poids c_i c'_j (coins 1/4, bords 1/2, intérieur 1)
    """
    xs_arr = np.asarray(xs, dtype=float)
    ys_arr = np.asarray(ys, dtype=float)

    nb_x = len(xs_arr)
    nb_y = len(ys_arr)

    #validation de la régularité et de l'ordre croissant des subdivisions xs et ys
    dx = _pas_regulier(xs_arr, "xs")
    dy = _pas_regulier(ys_arr, "ys")

    R, Z = np.meshgrid(xs_arr, ys_arr, indexing="ij")
    #vérification explicite de la forme (nb_x, nb_y) retournée par f
    V = _evaluer_forme(f(R, Z), (nb_x, nb_y))

    wx = np.array(
        [dx * (0.5 if i == 0 or i == nb_x - 1 else 1.0) for i in range(nb_x)],
        dtype=float,
    )
    wy = np.array(
        [dy * (0.5 if j == 0 or j == nb_y - 1 else 1.0) for j in range(nb_y)],
        dtype=float,
    )

    return weighted_sum_2d(V, wx, wy)


def integrate_simpson_2d(f, xs: np.ndarray, ys: np.ndarray) -> float:
    """!
    @brief Intégrale double par la méthode de Simpson
    @param f évaluateur de grille
    @param xs subdivision régulière de l'axe x (n_x intervalles)
    @param ys subdivision régulière de l'axe y (n_y intervalles)
    @return float approximation de l'intégrale double
    @pre n_x et n_y pairs (len(xs) - 1 et len(ys) - 1 pairs)
    @post erreur en O(Delta_x^4 + Delta_y^4) si f est C^4
    @details poids s_i s'_j (produit des poids 1, 4, 2, ..., 4, 1)
    """
    xs_arr = np.asarray(xs, dtype=float)
    ys_arr = np.asarray(ys, dtype=float)

    nb_x = len(xs_arr)
    nb_y = len(ys_arr)
    n_x = nb_x - 1
    n_y = nb_y - 1

    #validation de la régularité et de l'ordre croissant des subdivisions xs et ys
    dx = _pas_regulier(xs_arr, "xs")
    dy = _pas_regulier(ys_arr, "ys")

    if n_x % 2 != 0 or n_y % 2 != 0:
        raise ValueError(
            "Simpson exige un nombre pair d'intervalles n_x et n_y (len(xs)-1 et len(ys)-1 pairs)."
        )

    R, Z = np.meshgrid(xs_arr, ys_arr, indexing="ij")
    #vérification explicite de la forme (nb_x, nb_y) retournée par f
    V = _evaluer_forme(f(R, Z), (nb_x, nb_y))

    def _poids_simpson_1d(nb_pts: int, pas: float) -> np.ndarray:
        coeffs = []
        for k in range(nb_pts):
            if k == 0 or k == nb_pts - 1:
                coeffs.append(1.0)
            elif k % 2 == 1:
                coeffs.append(4.0)
            else:
                coeffs.append(2.0)
        return (pas / 3.0) * np.array(coeffs, dtype=float)

    wx = _poids_simpson_1d(nb_x, dx)
    wy = _poids_simpson_1d(nb_y, dy)

    return weighted_sum_2d(V, wx, wy)


# ---------------------------------------------------------------- 1D

def integrate_left_rectangle_1d(f, xs: np.ndarray) -> float:
    """!
    @brief Intégrale 1D par la méthode des rectangles à gauche
    @param f évaluateur 1D
    @param xs subdivision régulière (n_x intervalles)
    @return float approximation de l'intégrale
    @post erreur en O(Delta_x) ; exacte pour les polynômes de degré 0
    """
    xs_arr = np.asarray(xs, dtype=float)
    nb_x = len(xs_arr)
    n_x = nb_x - 1

    #validation de la régularité et de l'ordre croissant de xs
    dx = _pas_regulier(xs_arr, "xs")
    #vérification explicite de la forme (nb_x,) retournée par f
    v = _evaluer_forme(f(xs_arr), (nb_x,))

    w = np.array([dx if i < n_x else 0.0 for i in range(nb_x)], dtype=float)

    return weighted_sum_1d(v, w)


def integrate_midpoint_1d(f, xs: np.ndarray) -> float:
    """!
    @brief Intégrale 1D par la méthode des rectangles au point milieu
    @param f évaluateur 1D
    @param xs subdivision régulière (n_x intervalles)
    @return float approximation de l'intégrale
    @post erreur en O(Delta_x^2) ; exacte pour les polynômes de degré 1
    """
    xs_arr = np.asarray(xs, dtype=float)
    n_x = len(xs_arr) - 1

    #validation de la régularité et de l'ordre croissant de xs
    dx = _pas_regulier(xs_arr, "xs")

    mid_x = 0.5 * (xs_arr[:-1] + xs_arr[1:])
    #vérification explicite de la forme (n_x,) retournée par f sur les milieux
    v = _evaluer_forme(f(mid_x), (n_x,))

    w = np.full(n_x, dx, dtype=float)

    return weighted_sum_1d(v, w)


def integrate_trapezoid_1d(f, xs: np.ndarray) -> float:
    """!
    @brief Intégrale 1D par la méthode des trapèzes
    @param f évaluateur 1D
    @param xs subdivision régulière (n_x intervalles)
    @return float approximation de l'intégrale
    @post erreur en O(Delta_x^2) ; exacte pour les polynômes de degré 1
    """
    xs_arr = np.asarray(xs, dtype=float)
    nb_x = len(xs_arr)

    #validation de la régularité et de l'ordre croissant de xs
    dx = _pas_regulier(xs_arr, "xs")
    #vérification explicite de la forme (nb_x,) retournée par f
    v = _evaluer_forme(f(xs_arr), (nb_x,))

    w = np.array(
        [dx * (0.5 if i == 0 or i == nb_x - 1 else 1.0) for i in range(nb_x)],
        dtype=float,
    )

    return weighted_sum_1d(v, w)


def integrate_simpson_1d(f, xs: np.ndarray) -> float:
    """!
    @brief Intégrale 1D par la méthode de Simpson
    @param f évaluateur 1D
    @param xs subdivision régulière (n_x intervalles)
    @return float approximation de l'intégrale
    @pre n_x pair
    @post erreur en O(Delta_x^4) si f est C^4 ; exacte pour les polynômes de degré 3
    """
    xs_arr = np.asarray(xs, dtype=float)
    nb_x = len(xs_arr)
    n_x = nb_x - 1

    #validation de la régularité et de l'ordre croissant de xs
    dx = _pas_regulier(xs_arr, "xs")

    if n_x % 2 != 0:
        raise ValueError("Simpson 1D exige un nombre pair d'intervalles n_x.")

    #vérification explicite de la forme (nb_x,) retournée par f
    v = _evaluer_forme(f(xs_arr), (nb_x,))

    coeffs = []
    for k in range(nb_x):
        if k == 0 or k == nb_x - 1:
            coeffs.append(1.0)
        elif k % 2 == 1:
            coeffs.append(4.0)
        else:
            coeffs.append(2.0)

    w = (dx / 3.0) * np.array(coeffs, dtype=float)

    return weighted_sum_1d(v, w)
