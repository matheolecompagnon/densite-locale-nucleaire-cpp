# Ce qu'on calcule et ce qu'on trouve

Ce fichier explique les résultats de la partie Python (IPS-PROD), sans supposer qu'on a tout suivi en cours.

## Le problème en deux phrases

On a un noyau atomique. Le fichier `data/rho.arma` décrit où se trouvent ses particules, et à partir de lui on sait calculer la densité `rho(r_perp, z)` en n'importe quel point : `z` est la position le long de l'axe du noyau, `r_perp` la distance à cet axe.

Presque tout ce qu'on veut savoir sur le noyau (combien de particules, où est son centre, s'il est allongé ou aplati) s'obtient en **intégrant** rho multiplié par quelque chose. Tout le travail consiste à calculer ces intégrales, et à vérifier qu'on les calcule bien.

## Comment on calcule une intégrale sur ordinateur

On ne peut pas calculer une intégrale "exactement" en général. On découpe l'intervalle en petits morceaux de largeur `h` (le **pas**), on calcule la fonction en quelques points, et on additionne. Ça donne une valeur approchée.

On a codé quatre façons de faire (tâche C2) :

- **rectangles à gauche** : sur chaque morceau, on prend la valeur au bord gauche. Le plus simple, le moins précis.
- **point milieu** : on prend la valeur au milieu du morceau.
- **trapèzes** : on relie les points par des segments.
- **Simpson** : on relie les points par des paraboles. Le plus précis des quatre.

Plus `h` est petit, plus c'est précis, mais plus c'est long. La question est : **à quelle vitesse l'erreur diminue quand on réduit h ?**

## L'ordre d'une méthode

On dit qu'une méthode est **d'ordre p** si l'erreur est à peu près proportionnelle à `h^p`. Concrètement, quand on divise le pas par 2 :

| Méthode | Ordre | L'erreur est divisée par |
|---|---|---|
| rectangles à gauche | 1 | 2 |
| point milieu | 2 | 4 |
| trapèzes | 2 | 4 |
| Simpson | 4 | 16 |

Donc Simpson s'améliore beaucoup plus vite que les autres.

## Résultat 1 : le nombre de particules (O3)

Si on intègre juste rho sur tout l'espace, on doit trouver le nombre de particules. Il y a un moyen de le savoir sans intégrer : c'est la trace de la matrice `rho.arma` (la somme de sa diagonale), qui vaut **260**.

Avec Simpson, sur la boîte `r_perp` dans [0, 12] et `z` dans [-20, 20], avec 200 x 400 points, on trouve **260.000016**. La trace donne 260.000024. Les deux calculs sont d'accord, donc l'intégration marche.

Il faut une boîte assez grande : avec [0, 10] x [-15, 15] on ne trouve que 259.985, parce qu'il reste un peu de densité en dehors de la boîte.

## Résultat 2 : la forme du noyau (O3)

| Quantité | Valeur | Ce que ça veut dire |
|---|---|---|
| `<z>` | environ 0.000004 | le noyau est centré en z = 0 |
| `<r>` | 1118.1 | divisé par 260 particules : en moyenne, une particule est à 4.3 fm de l'axe |
| `<Q20>` | 630.8 | positif : le noyau est **allongé** le long de l'axe z (comme un ballon de rugby). Négatif voudrait dire aplati |

## Résultat 3 : les courbes de convergence (E1)

On calcule la même quantité avec des pas de plus en plus petits, et on regarde l'erreur. Comme on ne connaît pas la valeur exacte, on prend comme référence Simpson sur une grille très fine (640 x 1280 points), qui est précise à environ 1e-11 près.

On trace l'erreur en fonction du pas, avec des **échelles logarithmiques** sur les deux axes. Avec ces échelles, une erreur en `h^p` devient une droite de **pente p**. Il suffit donc de mesurer la pente pour lire l'ordre.

Figure : `pres/images/convergence_r.png` (pour `<r>`)

| Méthode | Pente attendue | Pente mesurée |
|---|---|---|
| rectangles à gauche | 1 | 1.10 |
| point milieu | 2 | 1.97 |
| trapèzes | 2 | 1.99 |
| Simpson | 4 | 3.92 |

C'est ce que dit la théorie.

Figure : `pres/images/convergence_Q20.png` (pour `<Q20>`)

Ici, le rectangle à gauche a une pente de **2** au lieu de 1, et ses points tombent pile sur ceux des trapèzes. Ce n'est pas un bug. L'erreur du rectangle à gauche a deux morceaux :

- un morceau en `h`, qui dépend de la valeur de la fonction aux bords de la boîte ;
- un morceau en `h^2`, comme les trapèzes.

Ici la fonction vaut presque 0 aux bords (en r = 0 à cause du facteur r_perp, et loin du noyau parce que rho y est nulle). Le morceau en `h` est donc minuscule. Pour `<Q20>`, le morceau en `h^2` est bien plus gros et c'est lui qu'on voit. Pour `<r>`, c'est l'inverse, et on retrouve bien la pente 1.

## Résultat 4 : la base est bien orthonormée (O4)

La densité est construite à partir de 374 fonctions de base `psi_a`. En théorie, elles sont **orthonormées** :

- l'intégrale de `psi_a * psi_a` vaut 1 ;
- l'intégrale de `psi_a * psi_b` vaut 0 si a et b sont différents.

On range toutes ces intégrales dans une matrice `S` de taille 374 x 374. Elle doit être la matrice identité (des 1 sur la diagonale, des 0 ailleurs). C'est un bon test : si on trouve autre chose, c'est que les fonctions ou l'intégration sont fausses.

Avec Simpson, sur la boîte [0, 15] x [-25, 25] :

| Grille | Plus grande erreur sur S |
|---|---|
| 200 x 400 | 0.000002 |
| 400 x 800 | 0.00000012 |
| 800 x 1600 | 0.0000000076 |

Chaque fois qu'on double le nombre de points, l'erreur est divisée par environ 16. C'est l'ordre 4 de Simpson qu'on retrouve.

## Résultat 5 : la quadrature exacte (E2)

Les fonctions de base ont une forme particulière : un polynôme multiplié par une exponentielle. Pour ce genre de fonction, il existe des méthodes, les **quadratures de Gauss**, qui donnent le résultat **exact** avec très peu de points, à condition de bien les choisir :

- en z : Gauss-Hermite ;
- en r_perp : Gauss-Laguerre.

Une quadrature de Gauss avec n points est exacte pour un polynôme de degré jusqu'à `2n - 1`. Dans notre base, le polynôme le plus haut est de degré 34, donc il faut **18 points**.

| Méthode | Points utilisés | Erreur sur S |
|---|---|---|
| Simpson (O4) | 401 x 801, soit environ 320 000 | 0.00000012 |
| Gauss (E2) | 18 x 18, soit 324 | 0.00000000000002 |

Avec 1000 fois moins de points, on est plusieurs millions de fois plus précis. L'erreur qui reste vient seulement des arrondis de l'ordinateur.

Avec **17 points**, en revanche, l'erreur vaut 1 : complètement faux. La raison est que les 17 points de Gauss-Hermite sont exactement les endroits où la fonction de base la plus haute (n_z = 17) vaut 0. La méthode "voit" une fonction nulle partout, et calcule 0 au lieu de 1.

## Ce qu'il faut retenir pour l'oral

1. Les quatre méthodes simples marchent, et elles convergent à la vitesse prévue par la théorie (pentes 1, 2, 2, 4).
2. Un ordre mesuré peut être meilleur que prévu quand la fonction est presque nulle aux bords (cas de Q20).
3. On vérifie les calculs de deux façons indépendantes : le nombre de particules (intégrale contre trace = 260) et S = identité.
4. Quand on connaît la forme des fonctions, les quadratures de Gauss sont exactes avec très peu de points, mais il faut le bon nombre de points : 18 marche, 17 donne n'importe quoi.

## Refaire les calculs

Depuis la racine du dépôt :

```sh
# tous les tests
for f in tests/python/test_*.py; do tests/python/venv/bin/python $f; done

# les deux figures de convergence (environ 20 s)
PYTHONPATH=python tests/python/venv/bin/python -m jmmm.e1_convergence
```
