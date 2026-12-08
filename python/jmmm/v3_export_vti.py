"""!
@file v3_export_vti.py
@author à compléter (responsable de la tâche V3)
@brief Export de la densité 3D au format VTK ImageData (.vti) pour ParaView.
@date 2026-12-02
@copyright Copyright (c) 2026
"""
import numpy as np


def export_vti(rho3d: np.ndarray, origin: tuple[float, float, float],
                 spacing: tuple[float, float, float], path: str) -> None:
    """!
    @brief Écrit rho3d dans un fichier .vti lisible par ParaView
    @param rho3d densité, forme (nx, ny, nz)
    @param origin coordonnées (x0, y0, z0) du premier point (fm)
    @param spacing pas (dx, dy, dz) de la grille (fm)
    @param path fichier de sortie (.vti)
    @post le fichier relu redonne rho3d, l'origine, le pas et l'ordre des axes
    """
    raise NotImplementedError("V3 : export_vti")
