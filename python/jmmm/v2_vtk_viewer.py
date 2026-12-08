"""!
@file v2_vtk_viewer.py
@author à compléter (responsable de la tâche V2)
@brief Visionneuse VTK interactive de la densité 3D.
@date 2026-12-02
@copyright Copyright (c) 2026
"""
import numpy as np


def show_density_3d(rho3d: np.ndarray, origin: tuple[float, float, float],
             spacing: tuple[float, float, float]) -> None:
    """!
    @brief Ouvre une fenêtre VTK interactive (rotation, zoom) sur rho3d
    @param rho3d densité, forme (nx, ny, nz)
    @param origin coordonnées (x0, y0, z0) du premier point (fm)
    @param spacing pas (dx, dy, dz) de la grille (fm)
    """
    raise NotImplementedError("V2 : show_density_3d")
