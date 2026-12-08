#!/usr/bin/env python3
"""!
@file test_v3_export_vti.py
@author à compléter (responsable de la tâche V3)
@brief Tests unitaires de python/jmmm/v3_export_vti.py : à faire passer pour la MR V3.
@details Lancement depuis la racine du dépôt : python3 tests/python/test_v3_export_vti.py
         Retirer chaque self.skipTest(...) en écrivant le test.
@date 2026-12-02
@copyright Copyright (c) 2026
"""
import os
import sys
import unittest

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "python"))

from jmmm import v3_export_vti as export_vti  # noqa: E402


class TestExportVTI(unittest.TestCase):

    def test_read_back(self):
        """le .vti relu redonne données, origine, pas et ordre des axes"""
        self.skipTest("à écrire (V3)")


if __name__ == "__main__":
    unittest.main()
