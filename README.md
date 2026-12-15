# prog-scientifique-jmmm

Projet de programmation scientifique (ENSIIE), en deux parties :

- **IPS-DEV** : calcul en C++ de la densité nucléaire `rho(r_perp, z)` à partir de `data/rho.arma`, avec plusieurs versions de l'algorithme et un benchmark.
- **IPS-PROD** : un paquet Python (`python/jmmm`) qui appelle ce code C++ pour intégrer la densité, vérifier les résultats et l'afficher en 3D.

Le détail de la partie C++ (options du Makefile, benchmark, Doxygen) est dans [README_dev.md](README_dev.md).

## Ce qu'il faut installer

Sur Debian ou Ubuntu :

```sh
sudo apt install g++ make libarmadillo-dev cxxtest swig python3-dev python3-venv
```

Toutes les commandes se lancent depuis la racine du dépôt.

## Partie C++ (IPS-DEV)

```sh
make run-release    # compile et lance le programme
make test           # tests unitaires CxxTest
```

## Partie Python (IPS-PROD)

### 1. Créer le venv

```sh
python3 -m venv .venv
.venv/bin/pip install numpy matplotlib vtk
```

### 2. Installer le module C++ dans le venv

```sh
make bindings PYTHON=.venv/bin/python
make bindings PYTHON=.venv/bin/python
```

Il faut bien lancer la commande deux fois. La première fois, SWIG crée `density_simulation.py` trop tard pour qu'il soit installé, et `import density_simulation` échoue.

Pour vérifier :

```sh
.venv/bin/python -c "import density_simulation"
```

### 3. Lancer les tests

```sh
for t in tests/python/test_*.py; do .venv/bin/python "$t"; done
```

Chaque fichier doit afficher `OK`. La liste des tests est dans [tests/python/README.md](tests/python/README.md).

### 4. Refaire les figures et la visualisation

```sh
# courbes de convergence, écrites dans pres/images/ (environ 20 s)
PYTHONPATH=python .venv/bin/python -m jmmm.e1_convergence

# densité 3D dans une fenêtre VTK (on peut la tourner à la souris)
.venv/bin/python python/jmmm/v2_vtk_viewer.py
# même chose, coupée en x = 0
.venv/bin/python python/jmmm/v2_vtk_viewer.py --cut
# sans fenêtre, enregistre density_3d.png
.venv/bin/python python/jmmm/v2_vtk_viewer.py --save --no-interactive
```

### Ce qu'on calcule et ce qu'on trouve

Les méthodes d'intégration, les résultats (nombre de particules, forme du noyau, ordres de convergence, quadrature de Gauss) et leur interprétation sont expliqués dans [python/README.md](python/README.md).

## Auteurs

Mathéo Glessmer, Matthieu Helluy, Mathéo Lecompagnon. Voir [AUTHORS.md](AUTHORS.md).
