# Bindings SWIG (density_simulation) {#page_bindings}

Le module Python `density_simulation` donne accès au code C++ d'IPS-DEV depuis Python. Il est généré par SWIG à partir des fichiers du dossier `bindings/`. Côté Python, seul `python/jmmm/o1_nucleus.py` l'importe.

## Ce qui est exposé

| Python | C++ | Remarques |
|---|---|---|
| `Basis(br, bz, N, Q)` | classe `Basis` (`basis.hpp`) | `rPart`, `zPart`, `basisFunc` ; `mMax` (entier), `nMax` et `n_zMax` (tableaux NumPy) |
| `rho_naif`, ..., `rho_ultimate(rVals, zVals, nbR, nbZ)` | `simulation.hpp` | renvoie un tableau (nbR, nbZ) avec `rho[i, j] = rho(r_i, z_j)` ; lit `data/rho.arma` en chemin relatif |
| `arma_load_mat(M, chemin)` | `density_simulation.h` | remplit `M`, tableau NumPy d'ordre Fortran |

## Conversion NumPy / Armadillo

La conversion est faite par armanpy (`bindings/include/armanpy/`). Les `arma::vec` attendus en entrée doivent être des tableaux NumPy de `float64` : une liste Python lève une `TypeError`. Une `arma::mat` passée par référence, comme dans `arma_load_mat`, doit être un tableau d'ordre Fortran, car Armadillo range ses matrices par colonnes.

## Fichiers

| Fichier | Rôle |
|---|---|
| `density_simulation.i` | interface SWIG : liste des en-têtes exposés, conversion des exceptions |
| `density_simulation.h` | fonctions ajoutées pour Python (`arma_load_mat`) |
| `setup.py` | extension `_density_simulation` : sources C++ compilées et bibliothèques liées |
| `pyproject.toml` | nom, version et dépendances du paquet (`numpy`, `swig`) |
| `Makefile` | `make` (installation dans le venv), `make uninstall`, `make clean` |
| `include/armanpy/` | conversion NumPy / Armadillo (bibliothèque externe) |

Les tests sont dans `tests/python/test_bindings.py`.

## Installation (bindings/README.md)

@include{doc} README.md

## Interface SWIG

@include density_simulation.i

## Compilation

@include setup.py

@verbinclude pyproject.toml

@verbinclude Makefile
