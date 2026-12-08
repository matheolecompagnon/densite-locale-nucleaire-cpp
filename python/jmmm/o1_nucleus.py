"""!
@file o1_nucleus.py
@author à compléter (responsable de la tâche O1)
@brief Accès aux bindings C++ (density_simulation) et numérotation des états.
@details Seul fichier du paquet qui importe les bindings : paramètres de la
         base, chemin de rho.arma et appel de rho_ultimate sont centralisés ici.
         Les fonctions rho_* chargent "data/rho.arma" en chemin relatif :
         exécuter depuis la racine du dépôt.
@date 2026-12-02
@copyright Copyright (c) 2026
"""
import os
import sys

import numpy as np

## Racine du dépôt (python/jmmm/o1_nucleus.py -> ../..)
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.append(os.path.join(ROOT, "bindings"))

import density_simulation as ds  # noqa: E402

## Paramètres de la base, valeurs du sujet IPS-PROD
## (https://dubrayn.github.io/IPS-PROD/project.html) : br = 1.935801664793151,
## bz = 2.829683956491218, N = 14, Q = 1.3, 374 états.
## src/simulation.cpp utilise les mêmes valeurs (corrigé en B0).
BR = 1.935801664793151
BZ = 2.829683956491218
N = 14
Q = 1.3

## Chemin de la matrice densité, relatif à la racine du dépôt.
RHO_PATH = "data/rho.arma"


def load_basis() -> "ds.Basis":
    """!
    @brief Construit la base du binding avec les paramètres du projet
    @return ds.Basis base (BR, BZ, N, Q)
    """
    raise NotImplementedError("O1 : load_basis")


def load_rho_matrix(path: str = RHO_PATH) -> np.ndarray:
    """!
    @brief Charge la matrice densité rho_(a b) depuis le fichier arma
    @param path chemin du fichier, relatif à la racine du dépôt
    @return np.ndarray matrice (374, 374), ordre Fortran
    @details M = np.zeros((1, 1), order="F") puis ds.arma_load_mat(M, path)
    """
    raise NotImplementedError("O1 : load_rho_matrix")


def rho(rs: np.ndarray, zs: np.ndarray) -> np.ndarray:
    """!
    @brief Densité locale rho(r_perp, z) sur une grille
    @param rs points en r_perp
    @param zs points en z
    @return np.ndarray matrice (len(rs), len(zs))
    @pre exécution depuis la racine du dépôt (rho_ultimate lit data/rho.arma)
    @details appelle ds.rho_ultimate(rs, zs, len(rs), len(zs))
    @post rho[i, j] = rho(rs[i], zs[j]) (orientation corrigée en B0)
    """
    raise NotImplementedError("O1 : rho")


def triplet_to_index(basis: "ds.Basis", m: int, n: int, nz: int) -> int:
    """!
    @brief Bijection (m, n, nz) -> indice de ligne/colonne dans rho.arma
    @param basis base du binding (troncature (N, Q))
    @param m quantum number
    @param n quantum number
    @param nz quantum number
    @return int indice i tel que M[i, j] = rho(m, n, nz, m_j, n_j, nz_j)
    @pre 0 <= m < basis.mMax ; 0 <= n < basis.nMax(m) ; 0 <= nz < basis.n_zMax(m, n)
    @post 0 <= i < 374 ; triplet_to_index et index_to_triplet sont réciproques l'une de l'autre
    @details utilise basis.nMax et basis.n_zMax du binding
    """
    raise NotImplementedError("O1 : triplet_to_index")


def index_to_triplet(basis: "ds.Basis", i: int) -> tuple[int, int, int]:
    """!
    @brief Bijection inverse : indice -> triplet (m, n, nz)
    @param basis base du binding
    @param i indice linéaire
    @return tuple[int, int, int] triplet (m, n, nz)
    @pre 0 <= i < 374
    @post triplet valide au sens des préconditions de triplet_to_index
    """
    raise NotImplementedError("O1 : index_to_triplet")
