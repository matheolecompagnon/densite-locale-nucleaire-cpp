"""!
@file v2_vtk_viewer.py
@author à compléter (responsable de la tâche V2)
@brief Visionneuse VTK interactive de la densité 3D.
@date 2026-12-02
@copyright Copyright (c) 2026
"""
import numpy as np
import vtk
from vtk.util import numpy_support

## Comportement par défaut, modifiable par les options de la ligne de commande.
interactive = True
save = False

## Coupe la densité en x > 0 avant l'affichage (lue uniquement dans __main__).
cut = False

## Fichier écrit quand save vaut True.
SAVE_PATH = "density_3d.png"

## Points de contrôle de la palette magma : (position normalisée, RGB).
MAGMA = [
    (0.00, (0.001, 0.000, 0.014)),
    (0.15, (0.110, 0.060, 0.270)),
    (0.30, (0.320, 0.070, 0.430)),
    (0.45, (0.550, 0.160, 0.410)),
    (0.60, (0.770, 0.300, 0.320)),
    (0.75, (0.930, 0.500, 0.200)),
    (0.90, (0.990, 0.750, 0.160)),
    (1.00, (0.990, 0.990, 0.750)),
]


def _to_image(rho3d: np.ndarray, origin: tuple[float, float, float],
              spacing: tuple[float, float, float]) -> vtk.vtkImageData:
    """!
    @brief Convertit rho3d (nx, ny, nz) en vtkImageData
    @param rho3d densité, forme (nx, ny, nz)
    @param origin coordonnées (x0, y0, z0) du premier point (fm)
    @param spacing pas (dx, dy, dz) de la grille (fm)
    @return vtk.vtkImageData image portant le champ scalaire "rho"
    """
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
    return image


def _color_map(rho_max: float) -> vtk.vtkColorTransferFunction:
    """!
    @brief Échelle de couleur magma sur [0, rho_max]
    @param rho_max valeur maximale de la densité
    @return vtk.vtkColorTransferFunction fonction de transfert couleur
    """
    ctf = vtk.vtkColorTransferFunction()
    for t, rgb in MAGMA:
        ctf.AddRGBPoint(t * rho_max, *rgb)
    return ctf


def _opacity_map(rho_max: float) -> vtk.vtkPiecewiseFunction:
    """!
    @brief Opacité : transparent sous le seuil, opaque au maximum
    @param rho_max valeur maximale de la densité
    @return vtk.vtkPiecewiseFunction fonction d'opacité
    """
    pwf = vtk.vtkPiecewiseFunction()
    threshold = 0.02 * rho_max
    pwf.AddPoint(0.0, 0.0)
    pwf.AddPoint(threshold, 0.0)
    for t in np.linspace(0, 1, 32):
        pwf.AddPoint(threshold + t * (rho_max - threshold), np.sqrt(t))
    return pwf


def show_density_3d(rho3d: np.ndarray, origin: tuple[float, float, float],
             spacing: tuple[float, float, float]) -> None:
    """!
    @brief Ouvre une fenêtre VTK interactive (rotation, zoom) sur rho3d
    @param rho3d densité, forme (nx, ny, nz)
    @param origin coordonnées (x0, y0, z0) du premier point (fm)
    @param spacing pas (dx, dy, dz) de la grille (fm)
    @details les globales interactive et save pilotent l'affichage et l'export PNG
    """
    rho_max = float(np.max(rho3d))
    if rho_max <= 0.0:
        raise ValueError("rho3d est nul partout : rien à afficher.")

    image = _to_image(rho3d, origin, spacing)

    # Rendu volumique : couleur et opacité pilotées par rho.
    mapper = vtk.vtkSmartVolumeMapper()
    mapper.SetInputData(image)
    mapper.SetBlendModeToComposite()
    mapper.SetRequestedRenderModeToRayCast()

    ctf = _color_map(rho_max)
    prop = vtk.vtkVolumeProperty()
    prop.SetColor(ctf)
    prop.SetScalarOpacity(_opacity_map(rho_max))
    prop.SetInterpolationTypeToLinear()
    prop.SetScalarOpacityUnitDistance(0.5)

    volume = vtk.vtkVolume()
    volume.SetMapper(mapper)
    volume.SetProperty(prop)

    renderer = vtk.vtkRenderer()
    renderer.SetBackground(0.05, 0.05, 0.08)
    renderer.AddVolume(volume)

    # Cadre et repère x / y / z.
    outline = vtk.vtkOutlineFilter()
    outline.SetInputData(image)
    outline_mapper = vtk.vtkPolyDataMapper()
    outline_mapper.SetInputConnection(outline.GetOutputPort())
    outline_actor = vtk.vtkActor()
    outline_actor.SetMapper(outline_mapper)
    outline_actor.GetProperty().SetColor(0.6, 0.6, 0.6)
    renderer.AddActor(outline_actor)

    # Repère x / y / z au centre, rendu en overlay pour rester visible.
    axes = vtk.vtkAxesActor()
    extent = (np.array(rho3d.shape) - 1) * np.array(spacing)
    axes.SetTotalLength(extent[0] * 0.25, extent[1] * 0.25, extent[2] * 0.25)
    axes.SetXAxisLabelText("x (fm)")
    axes.SetYAxisLabelText("y (fm)")
    axes.SetZAxisLabelText("z (fm)")
    for caption in (axes.GetXAxisCaptionActor2D(),
                    axes.GetYAxisCaptionActor2D(),
                    axes.GetZAxisCaptionActor2D()):
        caption.GetCaptionTextProperty().SetFontSize(20)
        # Sans ce mode, vtkCaptionActor2D impose sa propre taille de police (PROP).
        caption.GetTextActor().SetTextScaleModeToNone()

    # Overlay : les axes restent visibles au-dessus du volume.
    axes_renderer = vtk.vtkRenderer()
    axes_renderer.SetLayer(1)
    axes_renderer.SetPreserveColorBuffer(True)
    axes_renderer.SetPreserveDepthBuffer(True)
    axes_renderer.AddActor(axes)

    # Échelle de couleur.
    bar = vtk.vtkScalarBarActor()
    bar.SetLookupTable(ctf)
    bar.SetTitle("rho [fm^-3]")
    bar.SetNumberOfLabels(6)
    bar.SetLabelFormat("%.3g")
    bar.SetWidth(0.08)
    bar.SetHeight(0.55)
    bar.SetPosition(0.89, 0.22)
    bar.GetTitleTextProperty().SetColor(1, 1, 1)
    bar.GetLabelTextProperty().SetColor(1, 1, 1)
    renderer.AddActor(bar)

    renderer.ResetCamera()
    renderer.GetActiveCamera().Azimuth(35)
    renderer.GetActiveCamera().Elevation(20)
    renderer.ResetCameraClippingRange()

    # Graduations chiffrées sur les arêtes du pavé (ordre de grandeur x, y, z).
    cube_axes = vtk.vtkCubeAxesActor()
    cube_axes.SetBounds(image.GetBounds())
    cube_axes.SetCamera(renderer.GetActiveCamera())
    cube_axes.SetXTitle("x (fm)")
    cube_axes.SetYTitle("y (fm)")
    cube_axes.SetZTitle("z (fm)")
    cube_axes.SetFlyModeToOuterEdges()
    for i in range(3):
        cube_axes.GetLabelTextProperty(i).SetColor(1, 1, 1)
        cube_axes.GetLabelTextProperty(i).SetFontSize(10)
    renderer.AddActor(cube_axes)

    axes_renderer.SetActiveCamera(renderer.GetActiveCamera())

    window = vtk.vtkRenderWindow()
    window.SetNumberOfLayers(2)
    window.AddRenderer(renderer)
    window.AddRenderer(axes_renderer)
    window.SetSize(1000, 900)
    window.SetWindowName("Densite nucleaire 3D")

    if save:
        window.SetOffScreenRendering(1)
        window.Render()
        window_to_image = vtk.vtkWindowToImageFilter()
        window_to_image.SetInput(window)
        window_to_image.Update()
        writer = vtk.vtkPNGWriter()
        writer.SetFileName(SAVE_PATH)
        writer.SetInputConnection(window_to_image.GetOutputPort())
        writer.Write()

    if interactive:
        interactor = vtk.vtkRenderWindowInteractor()
        interactor.SetRenderWindow(window)
        window.SetOffScreenRendering(0)
        window.Render()
        interactor.Initialize()
        interactor.Start()


if __name__ == "__main__":
    import argparse
    import os
    import sys

    # Permet d'exécuter le fichier directement ou via python -m jmmm.v2_vtk_viewer.
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    from jmmm.v1_density3d import compute_density_3d

    parser = argparse.ArgumentParser(description="Visionneuse VTK de la densité 3D.")
    parser.add_argument("--save", action="store_true",
                        help="écrire %s" % SAVE_PATH)
    parser.add_argument("--no-interactive", action="store_true",
                        help="ne pas ouvrir la fenêtre")
    parser.add_argument("--cut", action="store_true",
                        help="annuler la moitié x > 0 (rendu en coupe)")
    args = parser.parse_args()

    save = args.save
    interactive = not args.no_interactive
    cut = args.cut

    nx, ny, nz = 32, 32, 64
    xmax, ymax, zmax = 10.0, 10.0, 20.0
    rho3d = compute_density_3d(nx, ny, nz, xmax, ymax, zmax)
    if cut:
        # Arrêter le plot à x = 0 : ne garder que la moitié x <= 0.
        nx_cut = rho3d.shape[0] // 2 if rho3d.shape[0] % 2 == 0 else rho3d.shape[0] // 2 + 1
        rho3d = rho3d[:nx_cut]
    origin = (-xmax, -ymax, -zmax)
    spacing = (2 * xmax / (nx - 1), 2 * ymax / (ny - 1), 2 * zmax / (nz - 1))
    show_density_3d(rho3d, origin, spacing)
