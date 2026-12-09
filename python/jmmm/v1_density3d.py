"""!
@file v1_density3d.py
@author Matthieu Helluy
@brief Densité locale 3D sur la grille cartésienne imposée par le sujet.
@details Grille 32 x 32 x 64 : x, y dans [-10, 10] fm, z dans [-20, 20] fm.
         Par symétrie cylindrique, rho(x, y, z) = rho(sqrt(x^2 + y^2), z).
@date 2026-12-02
@copyright Copyright (c) 2026
"""
import numpy as np

from . import o1_nucleus as nucleus


def compute_density_3d(nx: int = 32, ny: int = 32, nz: int = 64,
               xmax: float = 10.0, ymax: float = 10.0, zmax: float = 20.0) -> np.ndarray:
    """!
    @brief Calcule rho sur une grille cartésienne 3D
    @param nx nombre de points en x
    @param ny nombre de points en y
    @param nz nombre de points en z
    @param xmax x dans [-xmax, xmax] (fm)
    @param ymax y dans [-ymax, ymax] (fm)
    @param zmax z dans [-zmax, zmax] (fm)
    @return np.ndarray tableau de forme (nx, ny, nz)
    @post rho(x, y, z) ne dépend que de sqrt(x^2 + y^2) et de z
    @details mettre à plat r = sqrt(x^2 + y^2) sur la grille (x, y), appeler
             nucleus.rho(r, zs) une seule fois, puis remettre en forme (nx, ny, nz)
    """
    x = np.linspace(-xmax, xmax, nx)
    y = np.linspace(-ymax, ymax, ny)
    z = np.linspace(-zmax, zmax, nz)

    # r = sqrt(x^2 + y^2) pour chaque point (x, y)
    xx, yy = np.meshgrid(x, y, indexing="ij")
    r = np.sqrt(xx * xx + yy * yy).ravel()

    rho2d = np.asarray(nucleus.rho(r, z), dtype=np.float64)
    return rho2d.reshape(nx, ny, nz)