"""!
@file c4_ho.py
@author à compléter (responsable de la tâche C4)
@brief Représentation HO : matrice des observables dans la base d'oscillateur
       harmonique et calcul des observables par trace.
@details Principe (slides IPS-PROD) :
             <X> = Tr(X rho) = sum_(a b) X_(a b) rho_(b a),
         avec X_(a b) = <psi_a | X | psi_b>. La base {psi_a} étant
         orthonormée, S_(a b) = delta_(a b) (cas "N.A." du tableau du projet).
         Les éléments de matrice se calculent par la même intégrale double
         que les observables, mais terme à terme sur les fonctions de base :
             X_(a b) = 2 pi delta_(m_a, m_b)
                       * integral integral psi_a(r, z) X(r, z) psi_b(r, z) r dr dz.
         La méthode d'intégration est passée en paramètre (Integrator2D) :
         ce module n'importe pas c2_newton_cotes.
@date 2026-12-02
@copyright Copyright (c) 2026
"""
import numpy as np

from . import o1_nucleus as nucleus
from .aliases import Function2D, Integrator2D


# ---------------------------------------------------------------- base

def n_states(basis: "nucleus.ds.Basis") -> int:
    """!
    @brief Nombre d'états de la base tronquée
    @param basis base du binding
    @return int nombre total d'états (374 pour les paramètres du projet)
    @details somme des n_zMax(m, n) sur les m et n autorisés
    """
    return sum(int(basis.n_zMax[m, n])
               for m in range(basis.mMax)
               for n in range(basis.nMax[m]))


def index_to_triplet(basis: "nucleus.ds.Basis", i: int) -> tuple[int, int, int]:
    """!
    @brief Bijection indice linéaire -> triplet (m, n, nz)
    @param basis base du binding
    @param i indice linéaire, 0 <= i < n_states(basis)
    @return tuple[int, int, int] triplet (m, n, nz)
    @pre 0 <= i < n_states(basis)
    @details même ordre de parcours que rho.arma (m, puis n, puis nz) ;
             miroir de nucleus.index_to_triplet (tâche O1), dupliqué ici pour
             rendre le module HO autonome
    """
    idx = 0
    for m in range(basis.mMax):
        for n in range(basis.nMax[m]):
            for nz in range(basis.n_zMax[m, n]):
                if idx == i:
                    return m, n, nz
                idx += 1
    raise IndexError("indice %d hors de la base" % i)


def basis_function(basis: "nucleus.ds.Basis", index: int,
                   rs: np.ndarray, zs: np.ndarray) -> np.ndarray:
    """!
    @brief Évalue psi_index(r, z) = R(r, m, n) * Z(z, nz) sur une grille
    @param basis base du binding
    @param index indice linéaire de l'état
    @param rs points en r_perp
    @param zs points en z
    @return np.ndarray matrice (len(rs), len(zs)) des valeurs
    @details la phase e^(i m theta) disparaît (m_a = m_b dans rho) : on ne
             manipule que la partie réelle R(r) * Z(z)
    """
    m, n, nz = index_to_triplet(basis, index)
    R = np.asarray(basis.rPart(rs, m, n), dtype=np.float64)
    Z = np.asarray(basis.zPart(zs, nz), dtype=np.float64)
    return np.outer(R, Z)


# ---------------------------------------------------------------- noyaux

def operator_kernel(op: str) -> Function2D:
    """!
    @brief Fabrique l'évaluateur de grille du noyau X(r, z) * r (sans 2*pi)
    @param op nom de l'opérateur :
              "1"   -> r_perp                (recouvrement S_(a b))
              "r"   -> r_perp^2              (observable <r_perp>)
              "z"   -> z * r_perp            (observable <z>)
              "Q20" -> (1/4) sqrt(5/pi) * (2 z^2 - r_perp^2) * r_perp
    @return Function2D f(xs, ys) -> np.ndarray de forme (len(xs), len(ys))
    @pre op dans {"1", "r", "z", "Q20"}
    @details vectorisée (pas de boucle Python) ; le facteur r_perp est inclus
             car c'est l'élément de volume cylindrique
    """
    if op == "1":
        return lambda xs, ys: np.broadcast_to(xs[:, None], (len(xs), len(ys))).copy()
    if op == "r":
        return lambda xs, ys: np.broadcast_to((xs * xs)[:, None], (len(xs), len(ys))).copy()
    if op == "z":
        return lambda xs, ys: xs[:, None] * ys[None, :]
    if op == "Q20":
        c = 0.25 * np.sqrt(5.0 / np.pi)
        return lambda xs, ys: c * (2.0 * ys[None, :] ** 2 - xs[:, None] ** 2) * xs[:, None]
    raise ValueError("opérateur inconnu : %r" % (op,))


# ---------------------------------------------------------------- éléments de matrice

def matrix_element(basis: "nucleus.ds.Basis", a: int, b: int, op: str,
                   rs: np.ndarray, zs: np.ndarray,
                   integrator: Integrator2D) -> float:
    """!
    @brief Calcule X_(a b) = <psi_a | X | psi_b> dans la base HO
    @param basis base du binding
    @param a indice linéaire du premier état
    @param b indice linéaire du second état
    @param op une de {"1", "r", "z", "Q20"}
    @param rs subdivision régulière de [r_min, r_max]
    @param zs subdivision régulière de [z_min, z_max]
    @param integrator une des fonctions integrate_*_2d
    @return float X_(a b)
    @pre 0 <= a, b < n_states(basis) ; rs, zs réguliers ; précondition de
         parité si integrator est la version Simpson
    @post X_(a b) = 0 si m_a != m_b (m-diagonalité)
    @details construit l'évaluateur psi_a * noyau * psi_b, applique
             integrator puis multiplie par 2*pi*delta_(m_a, m_b)
    """
    m_a, _, _ = index_to_triplet(basis, a)
    m_b, _, _ = index_to_triplet(basis, b)
    if m_a != m_b:
        return 0.0

    kernel = operator_kernel(op)

    def f(xs: np.ndarray, ys: np.ndarray) -> np.ndarray:
        return (basis_function(basis, a, xs, ys)
                * kernel(xs, ys)
                * basis_function(basis, b, xs, ys))

    return 2.0 * np.pi * integrator(f, rs, zs)


def operator_matrix(basis: "nucleus.ds.Basis", op: str,
                    rs: np.ndarray, zs: np.ndarray,
                    integrator: Integrator2D,
                    indices: list[int] | None = None) -> np.ndarray:
    """!
    @brief Calcule la matrice X_(a b) de l'opérateur dans la base HO
    @param basis base du binding
    @param op une de {"1", "r", "z", "Q20"}
    @param rs subdivision régulière de [r_min, r_max]
    @param zs subdivision régulière de [z_min, z_max]
    @param integrator une des fonctions integrate_*_2d
    @param indices sous-ensemble d'indices à calculer (tous par défaut)
    @return np.ndarray matrice (len(indices), len(indices))
    @pre indices valides ; rs, zs réguliers ; parité si Simpson
    @post matrice symétrique et m-diagonale
    @details coût O(n^2) intégrales : passer un sous-ensemble d'indices pour
             une validation rapide ; la version de production exploite la
             structure bandée de X (voir c4_explication.typ)
    """
    if indices is None:
        indices = list(range(n_states(basis)))
    n = len(indices)
    X = np.zeros((n, n), dtype=np.float64)
    for i, a in enumerate(indices):
        for j, b in enumerate(indices):
            X[i, j] = matrix_element(basis, a, b, op, rs, zs, integrator)
    return X


def overlap_matrix(basis: "nucleus.ds.Basis", rs: np.ndarray, zs: np.ndarray,
                   integrator: Integrator2D,
                   indices: list[int] | None = None) -> np.ndarray:
    """!
    @brief Matrice de recouvrement S_(a b) = <psi_a | psi_b>
    @param basis base du binding
    @param rs subdivision régulière de [r_min, r_max]
    @param zs subdivision régulière de [z_min, z_max]
    @param integrator une des fonctions integrate_*_2d
    @param indices sous-ensemble d'indices (tous par défaut)
    @return np.ndarray matrice (len(indices), len(indices))
    @post S proche de l'identité (orthonormalité de la base)
    @details cas op = "1" de operator_matrix
    """
    return operator_matrix(basis, "1", rs, zs, integrator, indices)


# ---------------------------------------------------------------- observables

def observable_ho(basis: "nucleus.ds.Basis", op: str, rho: np.ndarray,
                  rs: np.ndarray, zs: np.ndarray,
                  integrator: Integrator2D,
                  indices: list[int] | None = None) -> float:
    """!
    @brief Calcule <X> = Tr(X rho) = sum_(a b) X_(a b) rho_(b a)
    @param basis base du binding
    @param op une de {"r", "z", "Q20"}
    @param rho matrice densité (n_states, n_states)
    @param rs subdivision régulière de [r_min, r_max]
    @param zs subdivision régulière de [z_min, z_max]
    @param integrator une des fonctions integrate_*_2d
    @param indices sous-ensemble d'indices (tous par défaut)
    @return float approximation de l'observable
    @pre rho.shape == (n_states(basis), n_states(basis)) ; indices valides
    @details X = operator_matrix(...) puis np.sum(X * rho.T) ; avec un
             sous-ensemble d'indices, la trace est partielle (validation)
    """
    X = operator_matrix(basis, op, rs, zs, integrator, indices)
    if indices is None:
        rho_block = rho
    else:
        rho_block = rho[np.ix_(indices, indices)]
    return float(np.sum(X * rho_block.T))


def check_orthonormality_ho(basis: "nucleus.ds.Basis", rs: np.ndarray,
                            zs: np.ndarray, integrator: Integrator2D,
                            indices: list[int] | None = None) -> dict:
    """!
    @brief Vérifie que S_(a b) ~ delta_(a b) dans la représentation HO
    @param basis base du binding
    @param rs subdivision régulière de [r_min, r_max]
    @param zs subdivision régulière de [z_min, z_max]
    @param integrator une des fonctions integrate_*_2d
    @param indices sous-ensemble d'indices (tous par défaut)
    @return dict {"max_err": float, "argmax": (i, j)}
    @details compare overlap_matrix à l'identité ; utile pour valider les
             noyaux et l'intégrateur avant de calculer les observables
    """
    S = overlap_matrix(basis, rs, zs, integrator, indices)
    err = np.abs(S - np.eye(S.shape[0]))
    i, j = np.unravel_index(int(np.argmax(err)), err.shape)
    return {"max_err": float(err[i, j]), "argmax": (int(i), int(j))}
