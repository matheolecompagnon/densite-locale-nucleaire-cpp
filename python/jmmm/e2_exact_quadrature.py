"""!
@file e2_exact_quadrature.py
@author à compléter (responsable de la tâche E2)
@brief Quadrature « exacte » : décomposition terme à terme sur les polynômes
       d'Hermite (en z) et de Laguerre généralisés (en r_perp).
@details Principe : pour chaque intégrale 1D, on détermine la partie polynomiale
         de l'intégrande (après changement de variable), on génère les poids de
         la bonne quadrature de Gauss (numpy.polynomial), puis on appelle
         c3.quadrature_1d (qui délègue à c1.weighted_sum_1d) avec ces poids et
         cette fonction. La trace finale sur les couples (a, b) est elle-même
         une somme pondérée (c1.weighted_sum_1d).

         Changements de variable x = z / b_z et eta = r_perp^2 / b_perp^2 :
         en z,   int Z_a Z_b z^p dz = b_z int e^(-x^2) [Z_a Z_b e^(x^2) (b_z x)^p] dx
                 avec Z_a Z_b e^(x^2) (b_z x)^p polynôme de degré nz_a + nz_b + p
                 -> Gauss-Hermite exact si n_points >= (nz_a + nz_b + p + 1) / 2.
         en r,   int R_a R_b r_perp^s r dr :
                 - s pair : en eta = r_perp^2/b_perp^2 (poids e^-eta),
                   R_a R_b e^eta (b_perp sqrt(eta))^s est un polynôme en eta de degré
                   |m| + n_a + n_b + s/2 -> Gauss-Laguerre exact si n suffisant ;
                 - s impair (opérateur r_perp) : en eta, g_r contiendrait eta^(1/2)
                   (non polynomial, jamais exact) ; on passe en u = r/b_perp
                   (poids e^-u^2 sur R) : g_r = u^(2|m|+s+1) L_a(u^2) L_b(u^2) est un
                   polynôme PAIR de degré 2|m|+s+1+2n_a+2n_b, donc repli
                   [0,+oo) -> R et Gauss-Hermite exact si n_points >= 15.
         Seul m_a = m_b contribue (m-diagonalité).
         Dans la base du projet (n_z <= 17, |m| + 2n <= 13) :
         n_points = 20 rend S_ab, <z>, <Q20> et <r_perp> exacts (machine).

         Ce module ne construit aucune matrice X_ab : les quadratures servent
         directement aux observables (somme pondérée sur les couples), et
         accessoirement à calculer X_ab pour la représentation HO (c4_ho),
         via matrix_element_exact.
@date 2026-12-02
@copyright Copyright (c) 2026
"""
import numpy as np

from . import o1_nucleus as nucleus
from .c1_weighted_sum import weighted_sum_1d
from .c3_quadrature import quadrature_1d
from .aliases import Function1D

## Constante de l'opérateur quadrupolaire Q20 = (1/4) sqrt(5/pi) (2 z^2 - r_perp^2)
_Q20 = 0.25 * np.sqrt(5.0 / np.pi)

## Puissances (p_z, s_r) de l'opérateur X = z^p_z r_perp^s_r dans les moments 1D
_OP_POWERS = {"1": (0, 0), "z": (1, 0), "r": (0, 1)}

## Constante de l'opérateur quadrupolaire Q20 = (1/4) sqrt(5/pi) (2 z^2 - r_perp^2)
_Q20 = 0.25 * np.sqrt(5.0 / np.pi)

def _gauss_weights(n_points: int) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """! @brief Génère les poids des quadratures de Gauss.
    @return (x, wx, eta, weta) : noeuds/poids Gauss-Hermite (poids e^-x^2 sur R)
            et Gauss-Laguerre (poids e^-eta sur R+).
    @details (x, wx) sert deux fois : en z (x = z/b_z) et, pour le moment radial
              à s impair, en u = r/b_perp (mêmes noeuds, repli [0,+oo) -> R).
    """
    x, wx = np.polynomial.hermite.hermgauss(n_points)
    eta, weta = np.polynomial.laguerre.laggauss(n_points)
    return x, wx, eta, weta


def _poly_z(basis: "nucleus.ds.Basis", nz_a: int, nz_b: int, p: int) -> Function1D:
    """! @brief Partie polynomiale (en x) de l'intégrande en z, poids e^-x^2 enlevé :
             g_z(x) = Z_a(b_z x) Z_b(b_z x) e^(x^2) (b_z x)^p = N N' H_a(x) H_b(x) (b_z x)^p.
    """
    def g(x: np.ndarray) -> np.ndarray:
        z = nucleus.BZ * x
        return (np.asarray(basis.zPart(z, nz_a)) * np.asarray(basis.zPart(z, nz_b))
                * np.exp(x**2) * (nucleus.BZ * x)**p)
    return g


def _z_moment(basis: "nucleus.ds.Basis", nz_a: int, nz_b: int, p: int,
              x: np.ndarray, wx: np.ndarray) -> float:
    """! @brief int Z(z, nz_a) Z(z, nz_b) z^p dz = b_z * int e^-x^2 g_z(x) dx,
             par quadrature de Gauss-Hermite (c3.quadrature_1d). Exact si deg g_z <= 2n-1.
    """
    return float(nucleus.BZ * quadrature_1d(_poly_z(basis, nz_a, nz_b, p), x, wx))


def _poly_r_eta(basis: "nucleus.ds.Basis", m: int, n_a: int, n_b: int, s: int) -> Function1D:
    """! @brief Partie polynomiale (en eta) de l'intégrande radiale pour s pair,
             poids e^-eta enlevé : g(eta) = R_a R_b e^eta (b_perp sqrt(eta))^s.
    """
    def g(eta: np.ndarray) -> np.ndarray:
        r = nucleus.BR * np.sqrt(eta)
        return (np.asarray(basis.rPart(r, m, n_a)) * np.asarray(basis.rPart(r, m, n_b))
                * np.exp(eta) * (nucleus.BR * np.sqrt(eta))**s)
    return g


def _poly_r_u(basis: "nucleus.ds.Basis", m: int, n_a: int, n_b: int, s: int) -> Function1D:
    """! @brief Partie polynomiale (en u = r/b_perp) de l'intégrande radiale pour s impair,
             poids e^-u^2 enlevé. Le facteur u vient du jacobien r dr = b_perp^2 u du.
    """
    def g(u: np.ndarray) -> np.ndarray:
        r = nucleus.BR * u
        return (np.asarray(basis.rPart(r, m, n_a)) * np.asarray(basis.rPart(r, m, n_b))
                * np.exp(u**2) * (nucleus.BR * u)**s * u)
    return g


def _r_moment(basis: "nucleus.ds.Basis", m: int, n_a: int, n_b: int, s: int,
              x: np.ndarray, wx: np.ndarray,
              eta: np.ndarray, weta: np.ndarray) -> float:
    """! @brief int_0^inf R(r, m, n_a) R(r, m, n_b) r_perp^s r dr
    @details deux quadratures selon la parité de s :
             - s pair : Gauss-Laguerre en eta (c3.quadrature_1d sur (eta, weta)),
               facteur b_perp^2/2 ; exact car g polynomial en eta ;
             - s impair (opérateur r_perp) : Gauss-Hermite en u = r/b_perp
               (c3.quadrature_1d sur (x, wx), mêmes noeuds qu'en z), repli
               [0,+oo) -> R car g est paire (facteur 1/2) ; exact car g
               polynomial en u de degré 2|m|+s+1+2n_a+2n_b <= 28 (n >= 15).
    """
    if s % 2 == 1:
        return float(0.5 * nucleus.BR**2
                     * quadrature_1d(_poly_r_u(basis, m, n_a, n_b, s), x, wx))
    return float(nucleus.BR**2 / 2.0
                 * quadrature_1d(_poly_r_eta(basis, m, n_a, n_b, s), eta, weta))


def matrix_element_exact(basis: "nucleus.ds.Basis", a: int, b: int, op: str,
                         n_points: int) -> float:
    """! @brief X_(a b) = <psi_a | X | psi_b> par quadrature exacte (sert au calcul
             de la matrice X_ab pour la représentation HO, voir c4_ho).
    @param basis base du binding
    @param a indice linéaire du premier état
    @param b indice linéaire du second état
    @param op une de {"1", "r", "z", "Q20"}
    @param n_points nombre de noeuds par axe
    @return float X_(a b)
    @post X_(a b) = 0 si m_a != m_b ; exact (machine) pour n_points >= 20
          pour tous les opérateurs, y compris "r" (moment radial en u = r/b_perp
          par Gauss-Hermite, repli pair)
    @details X_(a b) = 2 pi delta_(m_a, m_b) int int psi_a X psi_b r dr dz,
             factorisé en un moment z et un moment r (moments 1D par quadrature_1d) ;
             pour Q20 = (1/4)sqrt(5/pi)(2 z^2 - r_perp^2), linéarité :
             X_(a b) = 2 pi (1/4)sqrt(5/pi) [2 Z(nza,nzb,2) R(m,na,nb,0)
                                               - Z(nza,nzb,0) R(m,na,nb,2)]
    """
    if op not in ("1", "r", "z", "Q20"):
        raise ValueError(f"opérateur inconnu : {op!r} (attendu : '1', 'r', 'z' ou 'Q20')")

    m_a, n_a, nz_a = nucleus.index_to_triplet(basis, a)
    m_b, n_b, nz_b = nucleus.index_to_triplet(basis, b)

    # l'intégrale sur theta donne 2 pi si m_a == m_b, et 0 sinon
    if m_a != m_b:
        return 0.0

    x, wx, eta, weta = _gauss_weights(n_points)

    if op == "Q20":
        zz = _z_moment(basis, nz_a, nz_b, 2, x, wx)
        z0 = _z_moment(basis, nz_a, nz_b, 0, x, wx)
        r0 = _r_moment(basis, m_a, n_a, n_b, 0, x, wx, eta, weta)
        r2 = _r_moment(basis, m_a, n_a, n_b, 2, x, wx, eta, weta)
        return float(2.0 * np.pi * _Q20 * (2.0 * zz * r0 - z0 * r2))

    p_z, s_r = _OP_POWERS[op]
    return float(2.0 * np.pi
                 * _z_moment(basis, nz_a, nz_b, p_z, x, wx)
                 * _r_moment(basis, m_a, n_a, n_b, s_r, x, wx, eta, weta))


def compute_overlap_exact(basis: "nucleus.ds.Basis", a: int, b: int, n_points: int) -> float:
    """! @brief S_(a b) = <psi_a | psi_b> par quadrature exacte (cas op = "1")
    @param basis base du binding
    @param a indice linéaire du premier état
    @param b indice linéaire du second état
    @param n_points nombre de noeuds par axe
    @return float S_(a b)
    @post égal à delta_(a b) à la précision machine si n_points est suffisant
    @details dans la base du projet (n_z <= 17, |m| + 2n <= 13), n_points = 18 suffit :
             en z, H_nza H_nzb est de degré nz_a + nz_b <= 34 -> 18 points ;
             en r, eta^|m| L_na L_nb est de degré |m| + n_a + n_b <= 13 -> 8 points.
    """
    return matrix_element_exact(basis, a, b, "1", n_points)


def observable_quadrature(basis: "nucleus.ds.Basis", op: str, rho: np.ndarray,
                          n_points: int) -> float:
    """! @brief <X> par quadrature exacte, directement comme somme pondérée :
             <X> = 2 pi sum_(a b, m_a = m_b) rho_(a b) Z(nza,nzb,p_z) R(m,na,nb,s_r)
             (aucune matrice X_ab n'est construite ici).
    @param basis base du binding
    @param op une de {"1", "r", "z", "Q20"}
    @param rho matrice densité (n_states, n_states), symétrique réelle
    @param n_points nombre de noeuds de Gauss par axe
    @return float <X>
    @pre rho.shape == (n_states, n_states)
    @details exploite la m-diagonalité (seuls les couples m_a = m_b contribuent),
             met en cache les moments 1D (coût O(n_m^2) quadratures 1D), puis
             somme pondérée finale via c1.weighted_sum_1d. Exact (machine) pour
             n_points >= 20 pour tous les opérateurs, y compris "r".
    """
    if op not in ("1", "r", "z", "Q20"):
        raise ValueError(f"opérateur inconnu : {op!r} (attendu : '1', 'r', 'z' ou 'Q20')")

    n = int(np.asarray(rho).shape[0])
    states = [nucleus.index_to_triplet(basis, i) for i in range(n)]

    x, wx, eta, weta = _gauss_weights(n_points)

    z_cache: dict[tuple[int, int, int], float] = {}
    r_cache: dict[tuple[int, int, int, int], float] = {}

    def Z(nz_a: int, nz_b: int, p: int) -> float:
        key = (nz_a, nz_b, p)
        if key not in z_cache:
            z_cache[key] = _z_moment(basis, nz_a, nz_b, p, x, wx)
        return z_cache[key]

    def R(m: int, n_a: int, n_b: int, s: int) -> float:
        key = (m, n_a, n_b, s)
        if key not in r_cache:
            r_cache[key] = _r_moment(basis, m, n_a, n_b, s, x, wx, eta, weta)
        return r_cache[key]

    # couples (a, b) avec m_a = m_b (m-diagonalité) ; la trace est une somme
    # pondérée : poids = 2 pi rho_(a b), valeurs = produit des moments 1D.
    pairs = [(a, b) for a in range(n) for b in range(n) if states[a][0] == states[b][0]]
    weights = np.array([2.0 * np.pi * rho[a, b] for a, b in pairs], dtype=float)

    if op == "Q20":
        values = np.array([_Q20 * (2.0 * Z(states[a][2], states[b][2], 2) * R(states[a][0], states[a][1], states[b][1], 0)
                                   - Z(states[a][2], states[b][2], 0) * R(states[a][0], states[a][1], states[b][1], 2))
                           for a, b in pairs], dtype=float)
    else:
        p_z, s_r = _OP_POWERS[op]
        values = np.array([Z(states[a][2], states[b][2], p_z) * R(states[a][0], states[a][1], states[b][1], s_r)
                           for a, b in pairs], dtype=float)

    return float(weighted_sum_1d(values, weights))
