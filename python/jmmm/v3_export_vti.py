"""!
@file v3_export_vti.py
@author Matthieu Helluy
@brief Export de la densité 3D au format VTK ImageData (.vti) pour ParaView.
@date 2026-12-02
@copyright Copyright (c) 2026
"""
import numpy as np
import vtk
from vtk.util import numpy_support


def export_vti(rho3d: np.ndarray, origin: tuple[float, float, float],
                 spacing: tuple[float, float, float], path: str, cut: bool) -> None:
    """!
    @brief Écrit rho3d dans un fichier .vti lisible par ParaView
    @param rho3d densité, forme (nx, ny, nz)
    @param origin coordonnées (x0, y0, z0) du premier point (fm)
    @param spacing pas (dx, dy, dz) de la grille (fm)
    @param path fichier de sortie (.vti)
    @param cut rendu en coupe (n'exporte que pour les x < 0) 
    @post le fichier relu redonne rho3d (tronqué si cut), l'origine, le pas et l'ordre des axes
    """
    if cut:
        # Ne garder que la moitié x <= 0 ; origin reste la borne gauche.
        nx_cut = rho3d.shape[0] // 2 if rho3d.shape[0] % 2 == 0 else rho3d.shape[0] // 2 + 1
        rho3d = rho3d[:nx_cut]

    nx, ny, nz = rho3d.shape

    image = vtk.vtkImageData()
    image.SetDimensions(nx, ny, nz)
    image.SetOrigin(*origin)
    image.SetSpacing(*spacing)

    # vtkImageData attend x variant le plus vite : (nx, ny, nz) -> (nz, ny, nx).
    flat = np.ascontiguousarray(rho3d.transpose(2, 1, 0)).ravel()
    scalars = numpy_support.numpy_to_vtk(flat, deep=True, array_type=vtk.VTK_DOUBLE)
    scalars.SetName("rho")
    image.GetPointData().SetScalars(scalars)

    writer = vtk.vtkXMLImageDataWriter()
    writer.SetFileName(path)
    writer.SetInputData(image)
    writer.Write()
