"""!
@file e2_exact_quadrature.py
@author à compléter (responsable de la tâche E2)
@brief Quadrature « exacte » : décomposition terme à terme sur les polynômes
       d'Hermite (en z) et de Laguerre généralisés (en r_perp).
@details Changements de variable x = z / b_z et eta = r_perp^2 / b_perp^2 :
         en z,   int Z_a Z_b z^p dz = b_z int e^(-x^2) [Z_a Z_b e^(x^2) (b_z x)^p] dx
                 avec Z_a Z_b e^(x^2) (b_z x)^p polynôme de degré nz_a + nz_b + p
                 -> Gauss-Hermite exact si n_points >= (nz_a + nz_b + p + 1) / 2.
         en r,   int R_a R_b r_perp^s r dr = (b_r^2/2) b_r^s
                 int e^(-eta) [R_a R_b e^eta (b_r sqrt(eta))^s] d eta
                 avec R_a R_b e^eta = polynôme (eta^|m| L_na L_nb) de degré
                 |m| + n_a + n_b ; le facteur (sqrt(eta))^s ajoute s/2 :
                 - s pair : polynôme de degré |m| + n_a + n_b + s/2
                   -> Gauss-Laguerre exact si n_points >= (|m| + n_a + n_b + s/2 + 1) / 2 ;
                 - s impair (opérateur r_perp) : en eta, g_r contiendrait eta^(1/2)
                   (non polynomial, jamais exact) ; on fait donc le moment radial en
                   u = r/b_perp par Gauss-Hermite avec repli [0,+oo) -> R (g_r paire),
                   exact si n_points >= (|m| + n_a + n_b + 3/2).
         Seul m_a = m_b contribue (m-diagonalité).
         Dans la base du projet (n_z <= 17, |m| + 2n <= 13) :
         n_points = 20 rend S_ab, <z>, <Q20> ET <r_perp> exacts (machine).
@date 2026-12-02
@copyright Copyright (c) 2026
"""
import numpy as np

from . import o1_nucleus as nucleus

## Constante de l'opérateur quadrupolaire Q20 = (1/4) sqrt(5/pi) (2 z^2 - r_perp^2)
_Q20 = 0.25 * np.sqrt(5.0 / np.pi)

## Puissances (p_z, s_r) de l'opérateur X = z^p_z r_perp^s_r dans les moments 1D
_OP_POWERS = {"1": (0, 0), "z": (1, 0), "r": (0, 1)}


def _nodes(n_points: int) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """! @brief Noeuds/poids Gauss-Hermite (x, wx) et Gauss-Laguerre (eta, weta).
    @details (x, wx) sert deux fois : en z (x = z/b_z) et, pour le moment radial
              à s impair, en u = r/b_perp (mêmes noeuds, repli [0,+oo) -> R).
    """
    x, wx = np.polynomial.hermite.hermgauss(n_points)
    eta, weta = np.polynomial.laguerre.laggauss(n_points)
    return x, wx, eta, weta


def _z_moment(basis: "nucleus.ds.Basis", nz_a: int, nz_b: int, p: int,
              x: np.ndarray, wx: np.ndarray) -> float:
    """! @brief int Z(z, nz_a) Z(z, nz_b) z^p dz par Gauss-Hermite (exact si deg <= 2n-1) """
    z = nucleus.BZ * x
    g_z = (np.asarray(basis.zPart(z, nz_a)) * np.asarray(basis.zPart(z, nz_b))
           * np.exp(x**2) * (nucleus.BZ * x)**p)
    return float(nucleus.BZ * np.sum(wx * g_z))


def _r_moment(basis: "nucleus.ds.Basis", m: int, n_a: int, n_b: int, s: int,
              x: np.ndarray, wx: np.ndarray,
              eta: np.ndarray, weta: np.ndarray) -> float:
    """! @brief int_0^inf R(r, m, n_a) R(r, m, n_b) r_perp^s r dr
    @details deux quadratures selon la parité de s :
             - s pair (0, 2) : Gauss-Laguerre en eta = r^2/b_perp^2 (poids e^-eta) ;
               g_r = eta^|m| L_a L_b (b_perp sqrt(eta))^s est un polynôme en eta
               (degré |m| + n_a + n_b + s/2) -> exact si n_points suffisant ;
             - s impair (1, opérateur r_perp) : Gauss-Hermite en u = r/b_perp
               (poids e^-u^2), avec repli [0,+oo) -> R car g_r est paire :
               I_r = (b_perp^2/2) int_R e^-u^2 [R_a R_b e^u^2 (b_perp u)^s u] du.
               En eta, g_r contiendrait eta^(1/2) (non polynomial) : jamais exact.
               En u, g_r = u^(2|m|+s+1) L_a(u^2) L_b(u^2) est un polynôme pair de
               degré 2|m|+s+1+2n_a+2n_b <= 2*13+2 = 28 -> exact si n_points >= 15.
    """
    if s % 2 == 1:
        # Gauss-Hermite en u = r/b_perp, repli [0,+oo) -> R (g_r paire car s impair).
        # le facteur u vient du jacobien r dr = b_perp^2 u du ; le 1/2 du repli.
        u = x
        r = nucleus.BR * u
        g_r = (np.asarray(basis.rPart(r, m, n_a)) * np.asarray(basis.rPart(r, m, n_b))
               * np.exp(u**2) * (nucleus.BR * u)**s * u)
        return float(0.5 * nucleus.BR**2 * np.sum(wx * g_r))
    r = nucleus.BR * np.sqrt(eta)
    g_r = (np.asarray(basis.rPart(r, m, n_a)) * np.asarray(basis.rPart(r, m, n_b))
           * np.exp(eta) * (nucleus.BR * np.sqrt(eta))**s)
    return float(nucleus.BR**2 / 2.0 * np.sum(weta * g_r))


def matrix_element_exact(basis: "nucleus.ds.Basis", a: int, b: int, op: str,
                         n_points: int) -> float:
    """! @brief X_(a b) = <psi_a | X | psi_b> par quadrature de Gauss-Hermite x Gauss-Laguerre
    @param basis base du binding
    @param a indice linéaire du premier état
    @param b indice linéaire du second état
    @param op une de {"1", "r", "z", "Q20"}
    @param n_points nombre de noeuds par axe
    @return float X_(a b)
    @post X_(a b) = 0 si m_a != m_b ; exact (machine) pour n_points >= 20
          pour tous les opérateurs, y compris "r" (moment radial en u = r/b_perp
          par Gauss-Hermite, repli pair)
    @details X_(a b) = 2 pi delta_(m_a, m_b) int int psi_a X psi_b r dr dz ;
             le moment radial est fait par Gauss-Laguerre en eta (s pair) ou
             Gauss-Hermite en u = r/b_perp replié sur R (s impair, cas de r_perp) ;
             pour Q20 = (1/4)sqrt(5/pi)(2 z^2 - r_perp^2), on utilise la linéarité :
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

    x, wx, eta, weta = _nodes(n_points)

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
    """! @brief <X> = Tr(X rho) = sum_(a b) X_(a b) rho_(a b), X_(a b) par quadrature exacte
    @param basis base du binding
    @param op une de {"1", "r", "z", "Q20"}
    @param rho matrice densité (n_states, n_states), symétrique réelle
    @param n_points nombre de noeuds de Gauss par axe
    @return float <X>
    @pre rho.shape == (n_states, n_states)
    @details exploite la m-diagonalité (seuls les couples m_a = m_b contribuent)
             et met en cache les moments 1D : coût O(n_m^2) evaluations de moments,
             pas O(n_etats^2) intégrales. Exact pour "1", "z", "Q20" si
             n_points >= 20 ; pour "r" (facteur sqrt(eta) non polynomial),
             la quadrature converge avec n_points.
    """
    if op not in ("1", "r", "z", "Q20"):
        raise ValueError(f"opérateur inconnu : {op!r} (attendu : '1', 'r', 'z' ou 'Q20')")

    n = int(np.asarray(rho).shape[0])
    states = [nucleus.index_to_triplet(basis, i) for i in range(n)]

    x, wx, eta, weta = _nodes(n_points)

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

    if op == "Q20":
        def xab(ma, na, nza, nb, nzb):
            return (2.0 * np.pi * _Q20
                    * (2.0 * Z(nza, nzb, 2) * R(ma, na, nb, 0)
                       - Z(nza, nzb, 0) * R(ma, na, nb, 2)))
    else:
        p_z, s_r = _OP_POWERS[op]

        def xab(ma, na, nza, nb, nzb):
            return 2.0 * np.pi * Z(nza, nzb, p_z) * R(ma, na, nb, s_r)

    total = 0.0
    for a in range(n):
        ma, na, nza = states[a]
        for b in range(n):
            mb, nb, nzb = states[b]
            if mb == ma:
                total += rho[a, b] * xab(ma, na, nza, nb, nzb)
    return float(total)
