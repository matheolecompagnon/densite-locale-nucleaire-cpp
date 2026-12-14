# Changelog

Toutes les modifications notables du projet sont consignées ici.
Le format suit [Keep a Changelog](https://keepachangelog.com/fr/1.1.0/).

## [Non publié]

### Ajouté
- Bindings Python SWIG `density_simulation` installables via `pip install ./bindings` (cible `make bindings`), chaîne pip + setuptools exigée par le sujet IPS-PROD.
- Module `python/jmmm/c4_ho.py` : représentation HO (matrice X_ab, Tr(X rho)).
- Tests Python unitaires par module dans `tests/python/`.

### Corrigé
- `make test` trouvait les suites CxxTest dans `tests/cpp/`.
- `make python` robuste quand `numpy` ou `python-config` est absent de `$(PYTHON)`.
- La présentation IPS-PROD est à l'emplacement exigé `pres/index.html`.
