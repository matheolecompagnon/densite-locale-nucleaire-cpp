# Tests Python (IPS-PROD)

Un fichier de test par tâche ; 72 tests au total, tous passent.

## Prérequis

- le binding C++ installé (chaîne pip + setuptools, consigne IPS-PROD) :

  ```sh
  make bindings        # = pip install ./bindings  (module density_simulation)
  ```

- `data/rho.arma` présent (suivi dans le dépôt) ; les tests se lancent depuis
  la racine du dépôt et ajoutent `python/` au `sys.path` eux-mêmes.
- `vtk` uniquement pour `test_v3_export_vti.py` (utiliser l'environnement
  `.venv` du projet s'il est installé).

## Lancement

```sh
# depuis la racine du dépôt
for t in tests/python/test_*.py; do python3 "$t"; done
# ou un seul fichier
python3 tests/python/test_e2_exact_quadrature.py
```

Chaque fichier se termine par `unittest.main()` et affiche `OK` en cas de
succès.

## Détail par fichier

| fichier | ce qu'il vérifie | tests |
|:--|:--|--:|
| `test_bindings.py` | bindings SWIG : `rPart`, `zPart`, 1000 `Basis` sans crash, `rho_ultimate`, `arma_load_mat`, orientation de `rho[i, j]` sur grille non carrée, mauvais type rejeté | 7 |
| `test_c1_weighted_sum.py` | somme pondérée 1D/2D = boucle `for`, erreur si tailles différentes | 3 |
| `test_c2_newton_cotes.py` | Newton-Cotes : exact jusqu'au degré 0, 1, 1, 3 ; pentes 1, 2, 2, 4 ; 2D = produit de deux 1D | 7 |
| `test_c3_quadrature.py` | Gauss à `n` points exact jusqu'au degré `2n-1` (Legendre, Laguerre, Hermite) | 4 |
| `test_o1_nucleus.py` | paramètres `b_perp`, `b_z`, matrice `rho`, 374 états, triplet ↔ indice, ordre de `rho.arma` | 5 |
| `test_o2_o3_observables.py` | noyaux des observables (points asymétriques, forme, opérateur inconnu), `<1>`, accord des méthodes, `<z> = 0` si symétrique | 6 |
| `test_o4_overlap.py` | `S_ab = 0` si `m_a != m_b`, orthonormalité, symétrie | 3 |
| `test_e1_convergence.py` | pentes de convergence mesurées sur `<r_perp>` | 2 |
| `test_e2_exact_quadrature.py` | quadrature exacte : `S = I` à la précision machine (18+ points), échec à 17 points (racines de `H_17`), `<r_perp>` exact à 20 points, cohérence avec Simpson 2D | 14 |
| `test_c4_ho.py` | représentation HO : base (374 états), noyaux, `X_ab` par intégration 2D vs quadrature exacte, `matrix_element_exact`, `Tr(X rho)` sur sous-bloc, orthonormalité | 10 |
| `test_ipsprod_observables.py` | cohérence du tableau du sujet : toutes les méthodes donnent le même `<X>` ; `<1> = Tr(rho) = 260` ; boîte vs trace ; `<z> = 0` ; `Q20 > 0` | 5 |
| `test_v1_density3d.py` | densité 3D : forme, symétrie cylindrique, cohérence avec `rho` 2D, boîte personnalisée | 4 |
| `test_v3_export_vti.py` | export `.vti` : relecture du fichier, option de coupe (nécessite `vtk`) | 2 |

## Trois types de tests

- **Exactitude** : chaque méthode d'intégration doit être exacte sur les
  polynômes qu'elle sait intégrer.
- **Référence indépendante** : `<1>` doit être égal à `Tr(rho)` lu dans
  `data/rho.arma` ; `S` doit être l'identité.
- **Pièges** : grilles non carrées partout (une transposée ne passe pas
  inaperçue) ; les mauvaises entrées lèvent une erreur claire.
