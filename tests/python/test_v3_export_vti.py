#!/usr/bin/env python3
"""!
@file test_v3_export_vti.py
@author à compléter (responsable de la tâche V3)
@brief Tests unitaires de python/jmmm/v3_export_vti.py.
@details Lancement depuis la racine du dépôt : python3 tests/python/test_v3_export_vti.py
@date 2026-12-02
@copyright Copyright (c) 2026
"""
import os
import sys
import tempfile
import unittest

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "python"))

from jmmm import v3_export_vti as export_vti  # noqa: E402


def _read_vti(path):
    import vtk
    from vtk.util import numpy_support
    reader = vtk.vtkXMLImageDataReader()
    reader.SetFileName(path)
    reader.Update()
    img = reader.GetOutput()
    arr = numpy_support.vtk_to_numpy(img.GetPointData().GetScalars())
    nx, ny, nz = img.GetDimensions()
    # vtkImageData stocke x le plus vite : (nz, ny, nx) -> on remet (nx, ny, nz)
    return arr.reshape(nz, ny, nx).transpose(2, 1, 0), img


class TestExportVTI(unittest.TestCase):

    def test_read_back(self):
        """le .vti relu redonne données, origine, pas et ordre des axes"""
        rng = np.random.default_rng(42)
        rho3d = rng.random((4, 5, 6))
        origin = (-10.0, -10.0, -20.0)
        spacing = (20.0 / 3, 20.0 / 4, 40.0 / 5)
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "densite.vti")
            export_vti.export_vti(rho3d, origin, spacing, path, cut=False)
            back, img = _read_vti(path)
        self.assertEqual(img.GetDimensions(), (4, 5, 6))
        np.testing.assert_allclose(img.GetOrigin(), origin, rtol=1e-14)
        np.testing.assert_allclose(img.GetSpacing(), spacing, rtol=1e-14)
        np.testing.assert_allclose(back, rho3d, rtol=1e-14, atol=0.0)

    def test_cut(self):
        """cut=True : seule la moitié x <= 0 est exportée"""
        rho3d = np.arange(4 * 5 * 6, dtype=float).reshape(4, 5, 6)
        origin = (-10.0, -10.0, -20.0)
        spacing = (20.0 / 3, 20.0 / 4, 40.0 / 5)
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "coupe.vti")
            export_vti.export_vti(rho3d, origin, spacing, path, cut=True)
            back, img = _read_vti(path)
        self.assertEqual(img.GetDimensions(), (2, 5, 6))  # moitié des x
        np.testing.assert_allclose(back, rho3d[:2], rtol=1e-14, atol=0.0)
        # l'origine reste la borne gauche
        np.testing.assert_allclose(img.GetOrigin(), origin, rtol=1e-14)


if __name__ == "__main__":
    unittest.main()
