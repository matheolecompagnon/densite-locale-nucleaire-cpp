"""!
@file setup.py
@brief Compilation de l'extension _density_simulation avec setuptools et SWIG.
@details Compile density_simulation.i avec src/simulation.cpp, src/basis.cpp
         et src/poly.cpp, et lie Armadillo. Appelé par make (pip install .),
         la version et les dépendances étant dans pyproject.toml.
@date 2026-11-25
@copyright Copyright (c) 2026
"""
import numpy
import os
from setuptools import setup, Extension

# ==============================================================================
# ==============================================================================
# ==============================================================================

def get_env(key):
  try:
    v = os.environ[key]
  except:
    v = ''
  return v

module1 = Extension('_density_simulation',
                    include_dirs = ['./include/armanpy/', '../include', numpy.get_include()],
                    libraries = ['m', 'z', 'armadillo'],
                    sources = ['density_simulation.i', '../src/simulation.cpp', '../src/basis.cpp', '../src/poly.cpp'],
                    swig_opts = ["-c++", "-Wall", "-I.", "-I./include/armanpy/", "-I../include"])

setup (name = 'density_simulation',
       py_modules = ['density_simulation'],
       version = '1.0',
       description = 'This module is a binding for some CPP functions from project IPS-DEV. ',
       ext_modules = [module1])

