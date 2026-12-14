# Soutenance IPS-PROD : ce qu'il faut dire

Les slides sont dans `pres/index.html`. Elles ne gardent que des formules, des chiffres, des figures et quelques points courts. Le reste se dit à l'oral, et c'est ici. 15 slides pour 10 minutes, donc environ 40 secondes par slide. Les slides de résultats peuvent prendre un peu plus.

Pour ouvrir : `pres/index.html` dans Firefox, flèches pour avancer, `p` pour le mode présentateur.

Répartition selon qui a fait quoi (le nom entre parenthèses dans chaque titre indique qui parle) :

- M. Lecompagnon : slides 1, 2, 4, 11, 15 — sujet, observables (II.1) et tableau du sujet (VI.1), conclusion (5 slides, ~3 min 20)
- M. Helluy : slides 3, 5 à 7, 14 — système et bindings Python (3), théorie mathématique des méthodes d'intégration (II.2–II.4), visualisation VTK (5 slides, ~3 min 20)
- M. Glessmer : slides 8 à 10, 12, 13 — implémentation des méthodes d'intégration (contrat, tests, choix) et résultats E sur ces méthodes : convergence (VI.2), S = I (VI.3) (5 slides, ~3 min 20)

---

## 1. Titre (M. Lecompagnon)

"On a un noyau atomique dont on connaît la densité rho. Le but de cette partie : en tirer des grandeurs physiques. Toutes s'écrivent comme la formule affichée : une intégrale de rho multipliée par une fonction X. Tout notre travail, c'est de calculer ces intégrales et de vérifier qu'on les calcule bien."

## 2. Le sujet (M. Lecompagnon)

Reprendre les trois cadres, c'est le sujet tel que vous l'avez donné :

- **Calculer** les quatre observables et la matrice de recouvrement S, avec plusieurs méthodes : rectangles, trapèzes, quadratures, représentation HO.
- **Visualiser** la densité en 3D sur la grille imposée 32 x 32 x 64, avec une visionneuse VTK interactive et un rendu ParaView.
- **Contraintes** : calculs en Python et NumPy uniquement, en réutilisant le code C++ du premier projet via des bindings.

La formule du haut : rho est construite à partir de 374 fonctions de base, avec les paramètres du sujet (N = 14, Q = 1.3).

## 3. Le système étudié : noyau déformé, base HO (M. Helluy)

"Le système, c'est un noyau décrit dans une base d'oscillateur harmonique déformé. Chaque fonction de base se factorise : une partie angulaire e^{im theta}, une partie radiale en r_perp (Laguerre), une partie axiale en z (Hermite)."

- **Déformé** : les échelles de longueur b_perp et b_z sont différentes (rapport 1.46, déformation Q = 1.3). Le noyau n'est pas sphérique : il est allongé selon z. On le voit sur la coupe 2D à droite, calculée avec notre code C++.
- **Tronqué** : N = 14 limite les nombres quantiques (|m| + 2n <= 13, n_z <= 17), ce qui donne 374 états. La matrice densité rho_ab, 374 x 374, est fournie par le sujet : c'est notre point de départ, on ne la recalcule pas.
- Côté bindings (ce que j'ai fait en Python) : `o1_nucleus` expose la base (`load_basis`), la matrice (`arma_load_mat`) et la densité sur une grille (`rho_ultimate`, appel unique sur toute la grille). J'ai aussi corrigé l'orientation de `rho[i, j]` = rho(r_i, z_j) sur grille non carrée.
- **Symétrie de révolution** : autour de l'axe z, m est conservé. Conséquence pratique : S et rho sont diagonales par blocs en m, on ne calcule que les blocs.
- La trace de rho donne 260 : le noyau contient 260 neutrons.

## 4. Théorie : ce qu'on intègre (M. Lecompagnon)

- Première ligne : "Chaque fonction de base psi est le produit d'une partie en z (Hermite) et d'une partie en r (Laguerre). On est en coordonnées cylindriques : ça ajoute un facteur r_perp dans toutes les intégrales. Rien ne dépend de l'angle theta, donc l'intégrale sur theta donne 2 pi, ou 0 si les deux fonctions n'ont pas le même m."
- Les formules : "Chaque grandeur devient une intégrale double en r et z."
- Lire les points du bas : <1> nombre de particules, <z> centre, Q20 allongé ou aplati, S = I comme test.

## 5. Théorie : méthodes d'intégration (M. Helluy)

"Sur ordinateur on remplace l'intégrale par une somme : des valeurs de la fonction fois des poids. Le tableau donne les poids de chaque méthode et la vitesse à laquelle l'erreur diminue quand le pas h diminue : en h, en h^2 ou en h^4."

- Gauss : "Les quadratures de Gauss choisissent elles-mêmes où placer les points. Avec n points, elles sont exactes pour tout polynôme de degré jusqu'à 2n - 1."
- Le bas : "Après un changement de variable, nos fonctions de base sont exactement un polynôme fois une exponentielle. C'est le cadre de Gauss-Hermite en z et de Gauss-Laguerre en r. Donc S peut se calculer exactement."
- Côté théorie (ce que j'ai fait) : les poids et l'ordre d'erreur de chaque méthode viennent de l'analyse du reste de Taylor ; côté implémentation (M. Glessmer, slide 8), chaque méthode n'est qu'une liste de poids passée à la même somme pondérée.

## 6. Théorie : quadrature exacte (poids x polynôme) (M. Helluy)

"C'est le cœur de notre partie calcul. Après changement de variable, chaque intégrale 1D s'écrit poids exponentiel fois polynôme : en z avec x = z/b_z, le poids est e^{-x^2} et le reste est un produit de polynômes d'Hermite ; en r_perp avec eta = r_perp^2/b_perp^2, le poids est e^{-eta} et le reste est polynomial en eta."

- "Une quadrature de Gauss approche l'intégrale par une somme pondérée, et elle est exacte dès que le degré du polynôme est inférieur à 2n - 1."
- "Ici le degré maximal en z vient de H_17 au carré : degré 34. Il faut donc au moins 18 points. À 20 points, tout est exact à la précision machine."
- "Le piège à 17 points : les noeuds de Gauss-Hermite à 17 points sont exactement les zéros de H_17. La quadrature 'voit' une fonction nulle et trouve S_aa = 0 au lieu de 1 pour n_z = 17. Erreur = 1. C'est pourquoi il faut compter les degrés, pas seulement 'prendre beaucoup de points'."

## 7. Théorie : le cas r_perp (M. Helluy)

"Un observable résiste : r_perp. En eta, l'opérateur r_perp apporte un facteur racine de eta, qui n'est pas un polynôme : Gauss-Laguerre n'est jamais exact, même avec beaucoup de points."

- "La solution : changer de variable. En u = r_perp/b_perp, le jacobien r dr devient u du, et le noyau r_perp devient u^2 : l'intégrande est un polynôme PAIR en u fois e^{-u^2} sur [0, +inf)."
- "Comme il est pair, on replie l'intégrale sur R tout entier (facteur 1/2) : on retombe exactement dans le cadre de Gauss-Hermite, et le calcul devient exact. Degré maximal 28, donc exact dès 15 noeuds."
- "Résultat : <r_perp> = 1118.1149 exact à 20 noeuds, contre 1118.05 avec la quadrature approchée. C'est ce choix de variable qui rend la quadrature exacte possible pour les quatre observables."

## 8. Implémentation : un seul contrat (M. Glessmer)

"Tout repose sur une convention. Une fonction 2D reçoit l'axe des r et l'axe des z, et renvoie une matrice. Une méthode d'intégration reçoit une telle fonction et les deux axes, et renvoie un nombre."

- compute_observable : 4 lignes. On prend la fonction de l'observable, on la multiplie par rho, on intègre avec la méthode choisie, on multiplie par 2 pi.
- Les deux appels du bas : on change de méthode en changeant un argument.
- Les méthodes que j'ai implémentées (somme pondérée c1, Newton-Cotes c2, Gauss c3) sont toutes des `Integrator2D` : elles se branchent sur le même contrat, le reste du code ne change pas.
- rho_ultimate (le code C++) est appelé une seule fois sur toute la grille, pas point par point.
- Un seul fichier Python importe le code C++ : si le binding change, un seul endroit à modifier. Les observables reçoivent la méthode d'intégration en paramètre, donc les deux groupes ont pu avancer en parallèle.

## 9. Tests (M. Glessmer)

"Chaque partie a ses tests. 72 au total, tous passent. Le tableau dit ce que chaque groupe de tests vérifie." Le détail de chaque test est dans `tests/python/README.md`. Ne pas lire le tableau ligne par ligne : en citer deux ou trois (la grille non carrée des bindings, <1> = trace de rho, les 17 points de Gauss qui échouent exprès, <r_perp> exact à 20 points), puis donner les trois types de tests :

- **Exactitude** : chaque méthode que j'ai implémentée doit donner le résultat exact sur les polynômes qu'elle sait intégrer (une constante pour les rectangles, une droite pour les trapèzes, un degré 3 pour Simpson, degré 2n-1 pour Gauss). Ces tests ont été écrits en même temps que le code.
- **Référence indépendante** : le nombre de particules par intégration doit être égal à la trace de rho, qu'on lit directement dans le fichier. S doit être l'identité.
- **Pièges** : on teste sur des grilles non carrées, sinon une matrice transposée par erreur passerait inaperçue. Les mauvaises entrées doivent donner une erreur claire.

## 10. Choix (M. Glessmer)

Un tableau par choix :

1. **Taille de la boîte.** "On intègre sur une zone finie. Avec r jusqu'à 10 et z entre -15 et 15, on trouve 259.985 particules au lieu de 260 : il reste de la densité dehors. Avec r jusqu'à 12 et z entre -20 et 20, on trouve 260.000016, comme la trace."
2. **Finesse de la grille.** "Avec Simpson, chaque fois qu'on double le nombre de points, l'erreur sur S est divisée par 16. Il faut 400 x 800 points pour passer sous 1e-6."
3. **Nombre de points de Gauss.** "18 points donnent S = I à 2e-14. Avec 17, l'erreur vaut 1." Explication slide 6.

Le code : "On a dû corriger une incohérence : les méthodes d'intégration passaient des grilles 2D à la fonction, alors que le contrat dit des axes 1D, et le code C++ refusait les grilles 2D. On a aligné le code sur le contrat."

## 11. Résultats E : le tableau du sujet (M. Lecompagnon)

"C'est le tableau demandé dans le sujet, rempli avec nos valeurs." On a ajouté une colonne Simpson.

- Ligne S : plus la méthode est d'ordre élevé, plus S est proche de l'identité. La quadrature exacte arrive à 2.7e-14, la précision de l'ordinateur. À 14 noeuds, H_14 s'annule sur tous les noeuds de Gauss donc S_aa = 0 pour n_z >= 14 : la quadrature approchée montre une erreur de 1, c'est le piège du "trop peu de noeuds".
- Lignes observables : toutes les méthodes donnent les mêmes chiffres à 4 décimales (1118.11, ~0, 630.78). La quadrature exacte à 20 noeuds est exacte à la précision machine, y compris pour <r_perp> (slide 7).
- Physique : 260 particules, noyau centré (<z> à peu près 0), une particule est en moyenne à 4.3 fm de l'axe, et Q20 positif veut dire que le noyau est allongé le long de z, comme un ballon de rugby — ce qu'on voit aussi sur la coupe 2D de la slide 3.

## 12. Résultats E : convergence (M. Glessmer)

"On calcule la même grandeur avec des pas de plus en plus petits et on trace l'erreur. Les axes sont logarithmiques : une erreur en h^p devient une droite de pente p. Chaque courbe est une des méthodes que j'ai implémentées : les pentes mesurées confirment l'ordre théorique de chacune."

- À gauche, <r_perp> : on retrouve les pentes de la théorie, 1, 2, 2 et 4.
- À droite, Q20 : le rectangle à gauche a une pente 2 et tombe pile sur les trapèzes. Ce n'est pas un bug. Son erreur en h dépend des valeurs de la fonction aux bords, et ici la fonction est presque nulle aux bords. Il ne reste que l'erreur en h^2.

## 13. Résultats E : S = I (M. Glessmer)

"Chaque image est la matrice S - I, 374 x 374, obtenue avec les méthodes que j'ai implémentées (Simpson à gauche, Gauss à droite). Chaque point est une case. Sombre = proche de 0, jaune = plus grosse erreur."

Oui, la forme est normale, et elle s'explique :

- **les blocs sur la diagonale** : S vaut exactement 0 dès que deux fonctions n'ont pas le même m (symétrie de révolution, slide 3). On ne calcule même pas ces cases.
- **les rayures dans les blocs (Simpson)** : l'erreur n'apparaît que pour les paires dont les n_z ont la même parité. Si les parités sont différentes, le produit des deux fonctions est impair en z, et sur une grille symétrique la somme vaut exactement 0. On l'a vérifié : sur le premier bloc, toutes les erreurs au-dessus de 1e-10 sont des paires de même parité.
- **à droite, Gauss** : 18 x 18 points seulement, et l'erreur est partout au niveau des arrondis de l'ordinateur (1e-16 à 1e-14).
- Les 17 points : les noeuds de Gauss-Hermite à 17 points sont exactement les zéros de la fonction de base la plus haute (n_z = 17). La méthode voit une fonction nulle et trouve 0 au lieu de 1. Il faut donc bien compter les degrés (slide 6).

## 14. Résultats V : densité 3D avec VTK (M. Helluy)

"Pour la visualisation, on calcule la densité sur la grille imposée par le sujet, 32 x 32 x 64 points, et on l'affiche avec VTK."

- Calcul : grâce à la symétrie autour de l'axe, on calcule r = sqrt(x^2 + y^2) pour toute la grille et on appelle le code C++ une seule fois.
- À gauche, le noyau entier en rendu volumique : on voit surtout l'enveloppe, peu dense, violette.
- À droite, la même chose avec la moitié x > 0 retirée : on voit l'intérieur. Le cœur est dense (clair), et la densité tombe à 0 sur le bord. Le noyau est un peu plus long le long de z que de large, ce que disait déjà Q20 positif.
- Les axes x, y, z sont affichés en couleur, avec la barre de couleur de rho en fm^-3.
- Faire la démo en direct si possible : rotation à la souris, zoom, et l'option de coupe.
- La visionneuse interactive (`v2_vtk_viewer`) et l'export `.vti` (`v3_export_vti`, relu par ParaView) sont de moi : le tableau 3D leur est passé sans qu'ils dépendent du calcul.

## 15. Merci (M. Lecompagnon)

Remercier, proposer les questions.

---

## À faire avant la soutenance

- **Le sujet demande les slides dans `pres/index.html`** : c'est fait.
- **Répéter en chronométrant.** Objectif : 10 minutes, puis 5 minutes de questions.
- **Préparer la démo VTK** sur la machine de la salle. Les captures de la slide 14 servent de secours.
- **Capture ParaView** : si quelqu'un a ParaView, ouvrir le `.vti` exporté et ajouter la capture sur la slide 14.
- **Lier chaque figure à un script** : elles sont toutes produites par des scripts du dépôt (voir ci-dessous).

## Refaire les figures

Depuis la racine du dépôt :

```sh
# courbes de convergence
PYTHONPATH=python tests/python/venv/bin/python -m jmmm.e1_convergence
# coupe 2D de la densité (slide 3) : écrit images/density_naif_2D.png à la racine
make generate
mv images/density_naif_2D.png pres/images/density_naif_2D.png
# S - I
PYTHONPATH=python tests/python/venv/bin/python pres/scripts/figures_ips_prod.py
# captures VTK
PYTHONPATH=python tests/python/venv/bin/python -m jmmm.v2_vtk_viewer --save --no-interactive
mv density_3d.png pres/images/v2_vtk.png
PYTHONPATH=python tests/python/venv/bin/python -m jmmm.v2_vtk_viewer --save --no-interactive --cut
mv density_3d.png pres/images/v2_vtk_coupe.png
```
