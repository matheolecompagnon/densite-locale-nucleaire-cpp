# IPS-PROD : observables et intégration en Python {#page_ipsprod}

Suite d'IPS-DEV. À partir de la densité locale calculée en C++, on calcule en Python (NumPy uniquement) des intégrales sur l'espace : le nombre de particules, les observables r_perp, z et Q20, et le recouvrement S_ab des fonctions de base. On compare plusieurs méthodes d'intégration (rectangles, trapèzes, Simpson, quadratures de Gauss), puis on visualise la densité en 3D.

Code classé dans @ref ipsprod. Les formules et les choix de conception sont détaillés dans `explicitation_partie_calcul_ips.pdf`.

## Paramètres

br = 1.935801664793151 fm, bz = 2.829683956491218 fm, N = 14, Q = 1.3, soit 374 états. La matrice densité est dans `data/rho.arma`.

## Lien avec le C++

Les fonctions C++ sont appelées depuis Python par le module SWIG `density_simulation` : voir @subpage page_bindings. Seul `o1_nucleus.py` importe ce module. Les fonctions `rho_*` lisent `data/rho.arma` en chemin relatif : les calculs se lancent depuis la racine du dépôt.

## Organisation du paquet python/jmmm

Un fichier par tâche, dont le nom commence par l'identifiant de la tâche.

| Fichier | Contenu | Tâche |
|---|---|---|
| `aliases.py` | types `Function1D`, `Function2D`, `Integrator2D` | commun |
| `o1_nucleus.py` | accès aux bindings, numérotation des états | O1 |
| `c1_weighted_sum.py` | sommes pondérées 1D et 2D | C1 |
| `c2_newton_cotes.py` | rectangles à gauche, point milieu, trapèzes, Simpson | C2 |
| `c3_quadrature.py` | quadratures de Gauss | C3 |
| `o2_o3_observables.py` | noyaux et calcul des observables | O2, O3 |
| `o4_overlap.py` | recouvrement S_ab et orthonormalité | O4 |
| `e1_convergence.py` | ordres de convergence | E1 |
| `e2_exact_quadrature.py` | quadrature exacte terme à terme : S_ab et observables (Gauss-Hermite en z ; en r, Gauss-Laguerre en eta pour s pair, Gauss-Hermite en u=r/b replié sur R pour r_perp) | E2 |
| `c4_ho.py` | représentation HO : matrice X_ab et Tr(X rho) | C4 |
| `v1_density3d.py` | densité sur une grille 3D | V1 |
| `v2_vtk_viewer.py` | affichage VTK | V2 |
| `v3_export_vti.py` | export pour ParaView | V3 |

## Tests

Un fichier `tests/python/test_<module>.py` par module, lancé depuis la racine du dépôt :

```sh
python3 tests/python/test_bindings.py
python3 tests/python/test_c1_weighted_sum.py
```

Tous les modules ont leur fichier de tests (plus de `skipTest`).
