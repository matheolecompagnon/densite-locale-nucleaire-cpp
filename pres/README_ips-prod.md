# Soutenance IPS-PROD : ce qu'il faut dire

Les slides sont dans `pres/index.html`. Elles ne gardent que des formules, des chiffres, des figures et quelques points courts. Le reste se dit à l'oral, et c'est ici. 20 slides pour 10 minutes, donc environ 30 secondes par slide. Les zooms du diagramme des tâches et le planning vont vite, les slides de résultats peuvent prendre un peu plus.

Pour ouvrir : `pres/index.html` dans Firefox, flèches pour avancer, `p` pour le mode présentateur.

Répartition selon qui a fait quoi (les titres des slides ne portent pas de nom, la répartition est donnée ici) :

- M. Lecompagnon : slides 1, 2, 3, 6, 9, 16, 20 — sujet, tâches et planning (organisation), observables (III.1), tableau du sujet (VII.1), conclusion (7 slides, ~3 min 30)
- M. Glessmer : slides 4, 13, 14, 15, 17, 18 — zoom intégration du diagramme, implémentation des méthodes (contrat, tests, choix), résultats E sur ces méthodes : convergence (VII.2), S = I (VII.3) (6 slides, ~3 min)
- M. Helluy : slides 5, 7, 8, 10, 11, 12, 19 — zoom visualisation du diagramme, architecture, système et bindings Python (8), théorie mathématique des méthodes d'intégration (III.2–III.4), visualisation VTK (7 slides, ~3 min 30)

Dans les slides on ne parle pas de "C1, O3..." : les profs ne connaissent pas notre découpage. On parle par groupes, avec les mêmes couleurs partout :

| groupe | couleur | tâches |
|---|---|---|
| socle C++ | gris | bindings Python, correction des `rho_*` |
| intégration numérique | bleu | somme pondérée, Newton-Cotes, Gauss |
| observables | orange | fonctions à intégrer, calcul des observables, numérotation des états, S = I |
| études | violet | convergence, quadrature exacte, représentation HO |
| visualisation | vert | densité 3D, visionneuse VTK, rendu ParaView |

---

## Unités et interprétation physique (référence pour l'oral)

Rappel de la définition : `<X> = 2 pi ∫∫ X(r_perp, z) rho(r_perp, z) r_perp dr_perp dz`. Comme `rho` est en fm^-3 et `r_perp dr_perp dz` en fm^3, l'intégrale de `rho` seule est sans dimension, et `<X>` a les unités de `X`.

| objet | unités | interprétation physique |
|---|---|---|
| `psi_a(r)` fonctions de base | fm^(-3/2) | normalisées : ∫\|psi\|² d³r = 1 |
| `rho(r_perp, z)` densité locale | fm^-3 | nombre de neutrons par unité de volume au point (r_perp, z) |
| `rho_ab` matrice densité | sans unité | nombres d'occupation ; Tr(rho) = N |
| `<1>` | sans unité | nombre total de neutrons : N = 260 (= Tr(rho)) |
| `<z>` | fm | somme des z des neutrons ; `<z>`/N = cote du centre de masse (≈ 0 : noyau centré) |
| `<r_perp>` | fm | somme des distances à l'axe ; `<r_perp>`/N = 1118.1149/260 ≈ 4.30 fm = distance moyenne d'un neutron à l'axe z |
| `<Q20>` | fm^2 | moment quadrupolaire de masse, Q20 = (1/4) sqrt(5/pi) (2 z² − r_perp²) ; `<Q20>`/N ≈ 630.78/260 ≈ 2.43 fm² par neutron ; > 0 = noyau allongé selon z (prolaté, "ballon de rugby"), < 0 = aplati |
| `S_ab` | sans unité | recouvrement <psi_a \| psi_b> = delta_ab (base orthonormée) |
| `b_perp`, `b_z` | fm | longueurs de l'oscillateur harmonique déformé : 1.936 et 2.830 fm |
| boîte de la visu 3D | fm | x, y ∈ [−10, 10], z ∈ [−20, 20], grille 32 x 32 x 64 |

Règle pratique à l'oral : `<1>`, `<z>`, `<r_perp>`, `<Q20>` sont des **sommes sur les 260 neutrons** (grandeurs extensives) ; diviser par 260 donne la moyenne par neutron.

---

## 1. Titre (M. Lecompagnon)

"On a un noyau atomique dont on connaît la densité rho. Le but de cette partie : en tirer des grandeurs physiques. Toutes s'écrivent comme la formule affichée : une intégrale de rho multipliée par une fonction X. Tout notre travail, c'est de calculer ces intégrales et de vérifier qu'on les calcule bien."

## 2. Le sujet (M. Lecompagnon)

Reprendre les trois cadres, c'est le sujet tel que vous l'avez donné :

- **Calculer** les quatre observables et la matrice de recouvrement S, avec plusieurs méthodes : rectangles, trapèzes, quadratures, représentation HO.
- **Visualiser** la densité en 3D sur la grille imposée 32 x 32 x 64, avec une visionneuse VTK interactive et un rendu ParaView.
- **Contraintes** : calculs en Python et NumPy uniquement, en réutilisant le code C++ du premier projet via des bindings.

La formule du haut : rho est construite à partir de 374 fonctions de base, avec les paramètres du sujet (N = 14, Q = 1.3).

## 3. Organisation du projet : les tâches (vue complète) (M. Lecompagnon)

"On a découpé le travail en 15 tâches, rangées en groupes. Chaque colonne est un groupe, chaque flèche veut dire : cette tâche a besoin de celle d'avant. On va zoomer sur la moitié gauche, puis sur la droite."

- les initiales en haut à droite de chaque case : qui l'a faite ; la dernière ligne : le fichier ;
- l'astérisque : la tâche appelle le code C++ ;
- en rouge, le chemin critique : somme pondérée, Newton-Cotes, observables, convergence, soutenance. C'est ce chemin qu'on a fait en priorité.

## 4. Les tâches : socle, intégration, observables (zoom gauche) (M. Glessmer)

- Socle C++ : les bindings, qui permettent d'appeler le code C++ depuis Python, puis la correction des fonctions rho fournies.
- Intégration numérique (ce que j'ai implémenté) : la somme pondérée sert à tout le reste ; Newton-Cotes et Gauss sont construits dessus.
- Observables : les fonctions à intégrer et la numérotation des 374 états ; puis le calcul des observables et la vérification S = I, qui ont besoin d'une méthode d'intégration.

## 5. Les tâches : études, visualisation, soutenance (zoom droite) (M. Helluy)

- Études : les courbes de convergence (sur le chemin critique), la quadrature exacte, et la représentation HO.
- Visualisation (ce que j'ai faite) : la densité 3D, puis la visionneuse VTK et l'export pour ParaView. Elle ne dépend que du C++, donc elle a avancé en parallèle.
- Tout arrive à la soutenance.

## 6. Organisation du projet : planning (M. Lecompagnon)

"On a commencé le 18 novembre par les bindings Python. Début décembre, on a corrigé les fonctions rho et découpé le travail en tâches. Ensuite l'intégration et la visionneuse VTK en parallèle, puis les observables et les études. Soutenance le 16 décembre."

- Dates tirées de l'historique Git. Les étapes se chevauchent un peu : la visualisation a avancé en même temps que l'intégration, car elle n'en dépend pas.
- Une tâche = un fichier = une merge request. Ça évite les conflits Git qu'on avait eus en IPS-DEV.
- Les signatures des fonctions ont été écrites et figées avant de coder, pour que chacun puisse avancer sans attendre les autres.
- Chiffres : 43 merge requests, 15 tâches, 72 tests Python.

## 7. Organisation du projet : architecture (M. Helluy)

"Un fichier Python par tâche, avec les mêmes couleurs que le diagramme des tâches. Trait plein : un fichier en importe un autre. Tirets : ce n'est pas un import, la chose est passée au moment de l'appel."

- Un seul fichier, `o1_nucleus`, importe le code C++ (c'est mon binding). Si le C++ change, on ne modifie qu'un endroit.
- Les fichiers des observables et de S n'importent pas les méthodes d'intégration : on leur passe la méthode en paramètre (tirets). Les deux groupes ont donc pu être codés en même temps.
- Même idée pour la visualisation : la visionneuse VTK et l'export ParaView reçoivent le tableau 3D déjà calculé.
- `c3_quadrature` (somme pondérée `sum w_i g(x_i)` au-dessus de `c1`, noeuds/poids de Gauss lus dans `numpy.polynomial`) sert à la quadrature exacte `e2` et aux méthodes approchées ; seules les méthodes d'intégration reçoivent les noeuds en argument.
- `aliases` contient les types partagés, importés par presque tous les fichiers (pas de flèche pour ne pas surcharger).

## 8. Le système étudié : noyau déformé, base HO (M. Helluy)

"Le système, c'est un noyau décrit dans une base d'oscillateur harmonique déformé. Chaque fonction de base se factorise : une partie angulaire e^{im theta}, une partie radiale en r_perp (Laguerre), une partie axiale en z (Hermite)."

- **Déformé** : les échelles de longueur b_perp et b_z sont différentes (rapport 1.46, déformation Q = 1.3). Le noyau n'est pas sphérique : il est allongé selon z. On le voit sur la coupe 2D à droite, calculée avec notre code C++.
- **Tronqué** : N = 14 limite les nombres quantiques (|m| + 2n <= 13, n_z <= 17), ce qui donne 374 états. La matrice densité rho_ab, 374 x 374, est fournie par le sujet : c'est notre point de départ, on ne la recalcule pas.
- Côté bindings (ce que j'ai fait en Python) : `o1_nucleus` expose la base (`load_basis`), la matrice (`arma_load_mat`) et la densité sur une grille (`rho_ultimate`, appel unique sur toute la grille). J'ai aussi corrigé l'orientation de `rho[i, j]` = rho(r_i, z_j) sur grille non carrée.
- **Symétrie de révolution** : autour de l'axe z, m est conservé. Conséquence pratique : S et rho sont diagonales par blocs en m, on ne calcule que les blocs.
- La trace de rho donne 260 : le noyau contient 260 neutrons.

## 9. Théorie : ce qu'on intègre (M. Lecompagnon)

- Première ligne : "Chaque fonction de base psi est le produit d'une partie en z (Hermite) et d'une partie en r (Laguerre). On est en coordonnées cylindriques : ça ajoute un facteur r_perp dans toutes les intégrales. Rien ne dépend de l'angle theta, donc l'intégrale sur theta donne 2 pi, ou 0 si les deux fonctions n'ont pas le même m."
- Les formules : "Chaque grandeur devient une intégrale double en r et z." Ce sont les observables que j'ai définis (les noyaux de O2/O3).
- Lire les points du bas : <1> nombre de particules, <z> centre, Q20 allongé ou aplati, S = I comme test.
- Unités à dire à l'oral : rho en fm^-3, <1> sans unité (260 neutrons), <z> et <r_perp> en fm (sommes sur les 260 neutrons, /260 pour la moyenne par neutron), <Q20> en fm^2, S sans unité — tableau de référence « Unités et interprétation physique » en haut du script.

## 10. Théorie : méthodes d'intégration (M. Helluy)

"Sur ordinateur on remplace l'intégrale par une somme : des valeurs de la fonction fois des poids. Le tableau donne les poids de chaque méthode et la vitesse à laquelle l'erreur diminue quand le pas h diminue : en h, en h^2 ou en h^4."

- Gauss : "Les quadratures de Gauss choisissent elles-mêmes où placer les points. Avec n points, elles sont exactes pour tout polynôme de degré jusqu'à 2n - 1."
- Le bas : "Après un changement de variable, nos fonctions de base sont exactement un polynôme fois une exponentielle. C'est le cadre de Gauss-Hermite en z (x = z/b_z) et de Gauss-Laguerre en r_perp (eta = r_perp^2/b_perp^2, moments pairs s pair). Donc S peut se calculer exactement. Pour r_perp lui-même (s impair), voir slide 12."
- Côté théorie (ce que j'ai fait) : les poids et l'ordre d'erreur de chaque méthode viennent de l'analyse du reste de Taylor ; côté implémentation (M. Glessmer, slide 13), chaque méthode n'est qu'une liste de poids passée à la même somme pondérée.

## 11. Théorie : quadrature exacte (poids x polynôme) (M. Helluy)

"C'est le cœur de notre partie calcul. Après changement de variable, chaque intégrale 1D s'écrit poids exponentiel fois polynôme : en z avec x = z/b_z, le poids est e^{-x^2} et le reste est un produit de polynômes d'Hermite ; en r_perp pour les moments pairs (s pair), avec eta = r_perp^2/b_perp^2, le poids est e^{-eta} ; le cas de r_perp lui-même (s impair) est la slide 12."

- "Une quadrature de Gauss approche l'intégrale par une somme pondérée, et elle est exacte dès que le degré du polynôme est inférieur à 2n - 1."
- "Ici le degré maximal en z vient de H_17 au carré : degré 34. Il faut donc au moins 18 points. À 20 points, tout est exact à la précision machine."
- "Le piège à 17 points : les noeuds de Gauss-Hermite à 17 points sont exactement les zéros de H_17. La quadrature 'voit' une fonction nulle et trouve S_aa = 0 au lieu de 1 pour n_z = 17. Erreur = 1. C'est pourquoi il faut compter les degrés, pas seulement 'prendre beaucoup de points'."

## 12. Théorie : le cas r_perp (M. Helluy)

"Pour r_perp, on change de variable : u = r_perp/b_perp. Le jacobien r dr devient b_perp^2 u du, et le noyau r_perp devient b_perp u : l'intégrande est un polynôme PAIR en u fois e^{-u^2} sur [0, +inf)."

- "Comme il est pair, on replie l'intégrale sur R tout entier (facteur 1/2) : on retombe exactement dans le cadre de Gauss-Hermite, et le calcul est exact. Degré maximal 28, donc exact dès 15 noeuds."
- "Résultat : <r_perp> = 1118.1149 exact à 20 noeuds. C'est ce choix de variable qui rend la quadrature exacte possible pour les quatre observables."

## 13. Implémentation : un seul contrat (M. Glessmer)

"Tout repose sur une convention. Une fonction 2D reçoit l'axe des r et l'axe des z, et renvoie une matrice. Une méthode d'intégration reçoit une telle fonction et les deux axes, et renvoie un nombre."

- compute_observable : 4 lignes. On prend la fonction de l'observable, on la multiplie par rho, on intègre avec la méthode choisie, on multiplie par 2 pi.
- Les deux appels du bas : on change de méthode en changeant un argument.
- Les méthodes que j'ai implémentées (somme pondérée c1, Newton-Cotes c2, Gauss c3) sont toutes des `Integrator2D` : elles se branchent sur le même contrat, le reste du code ne change pas.
- rho_ultimate (le code C++) est appelé une seule fois sur toute la grille, pas point par point.

## 14. Tests (M. Glessmer)

"Chaque partie a ses tests. 72 au total, tous passent. Le tableau dit ce que chaque groupe de tests vérifie." Le détail de chaque test est dans `tests/python/README.md`. Ne pas lire le tableau ligne par ligne : en citer deux ou trois (la grille non carrée des bindings, <1> = trace de rho, les 17 points de Gauss qui échouent exprès, <r_perp> exact à 20 points), puis donner les trois types de tests :

- **Exactitude** : chaque méthode que j'ai implémentée doit donner le résultat exact sur les polynômes qu'elle sait intégrer (une constante pour les rectangles, une droite pour les trapèzes, un degré 3 pour Simpson, degré 2n-1 pour Gauss). Ces tests ont été écrits en même temps que le code.
- **Référence indépendante** : le nombre de particules par intégration doit être égal à la trace de rho, qu'on lit directement dans le fichier. S doit être l'identité.
- **Pièges** : on teste sur des grilles non carrées, sinon une matrice transposée par erreur passerait inaperçue. Les mauvaises entrées doivent donner une erreur claire.

## 15. Choix (M. Glessmer)

Un tableau par choix :

1. **Taille de la boîte.** "On intègre sur une zone finie. Avec r jusqu'à 10 et z entre -15 et 15, on trouve 259.985 particules au lieu de 260 : il reste de la densité dehors. Avec r jusqu'à 12 et z entre -20 et 20, on trouve 260.000016, comme la trace."
2. **Finesse de la grille.** "Avec Simpson, chaque fois qu'on double le nombre de points, l'erreur sur S est divisée par 16. Il faut 400 x 800 points pour passer sous 1e-6."
3. **Nombre de points de Gauss.** "18 points donnent S = I à 2e-14. Avec 17, l'erreur vaut 1." Explication slide 11.

Le code : "On a dû corriger une incohérence : les méthodes d'intégration passaient des grilles 2D à la fonction, alors que le contrat dit des axes 1D, et le code C++ refusait les grilles 2D. On a aligné le code sur le contrat."

## 16. Résultats E : le tableau du sujet (M. Lecompagnon)

"C'est le tableau demandé dans le sujet, rempli avec nos valeurs." On a ajouté une colonne Simpson.

- Ligne S : plus la méthode est d'ordre élevé, plus S est proche de l'identité. La quadrature exacte arrive à 2.7e-14, la précision de l'ordinateur. À 14 noeuds, H_14 s'annule sur tous les noeuds de Gauss donc S_aa = 0 pour n_z >= 14 : la quadrature approchée montre une erreur de 1, c'est le piège du "trop peu de noeuds".
- Lignes observables : toutes les méthodes donnent les mêmes chiffres à 4 décimales (1118.11, ~0, 630.78). La quadrature exacte à 20 noeuds est exacte à la précision machine, y compris pour <r_perp> (slide 12).
- Physique : 260 particules, noyau centré (<z> à peu près 0), une particule est en moyenne à 4.3 fm de l'axe (<r_perp>/260 = 1118.1149/260), et Q20 positif veut dire que le noyau est allongé le long de z, comme un ballon de rugby (<Q20> en fm^2, ~2.43 fm^2 par neutron) — ce qu'on voit aussi sur la coupe 2D de la slide 8. Unités : voir le tableau en haut du script.

## 17. Résultats E : convergence (M. Glessmer)

"On calcule la même grandeur avec des pas de plus en plus petits et on trace l'erreur. Les axes sont logarithmiques : une erreur en h^p devient une droite de pente p. Chaque courbe est une des méthodes que j'ai implémentées : les pentes mesurées confirment l'ordre théorique de chacune."

- À gauche, <r_perp> : pentes mesurées 1.10, 1.97, 1.99, 3.92 pour 1, 2, 2, 4 attendus (slide VII.2).
- À droite, Q20 : le rectangle à gauche a une pente 2 et tombe pile sur les trapèzes. Ce n'est pas un bug. Son erreur en h dépend des valeurs de la fonction aux bords, et ici la fonction est presque nulle aux bords. Il ne reste que l'erreur en h^2.

## 18. Résultats E : S = I (M. Glessmer)

"L'image montre la matrice S - I, 374 x 374, en deux panneaux : Simpson 200 x 400 à gauche, Gauss 18 points à droite (les deux méthodes que j'ai implémentées, voir `pres/scripts/figures_ips_prod.py`). Chaque point est une case. Sombre = proche de 0, jaune = plus grosse erreur."

Oui, la forme est normale, et elle s'explique :

- **les blocs sur la diagonale** : S vaut exactement 0 dès que deux fonctions n'ont pas le même m (symétrie de révolution, slide 8). On ne calcule même pas ces cases.
- **les rayures dans les blocs (Simpson)** : l'erreur n'apparaît que pour les paires dont les n_z ont la même parité. Si les parités sont différentes, le produit des deux fonctions est impair en z, et sur une grille symétrique la somme vaut exactement 0. On l'a vérifié : sur le premier bloc, toutes les erreurs au-dessus de 1e-10 sont des paires de même parité.
- **à droite, Gauss** : 18 x 18 points seulement, et l'erreur est partout au niveau des arrondis de l'ordinateur (1e-16 à 1e-14).
- Les 17 points : les noeuds de Gauss-Hermite à 17 points sont exactement les zéros de la fonction de base la plus haute (n_z = 17). La méthode voit une fonction nulle et trouve 0 au lieu de 1. Il faut donc bien compter les degrés (slide 11).

## 19. Résultats V : densité 3D avec VTK (M. Helluy)

"Pour la visualisation, on calcule la densité sur la grille imposée par le sujet, 32 x 32 x 64 points, et on l'affiche avec VTK."

- Calcul : grâce à la symétrie autour de l'axe, on calcule r = sqrt(x^2 + y^2) pour toute la grille et on appelle le code C++ une seule fois.
- À gauche, le noyau entier en rendu volumique : on voit surtout l'enveloppe, peu dense, violette.
- À droite, la même chose avec la moitié x > 0 retirée : on voit l'intérieur. Le cœur est dense (clair), et la densité tombe à 0 sur le bord. Le noyau est un peu plus long le long de z que de large, ce que disait déjà Q20 positif.
- Les axes x, y, z sont affichés en couleur, avec la barre de couleur de rho en fm^-3.
- Faire la démo en direct si possible : rotation à la souris, zoom, et l'option de coupe.
- La visionneuse interactive (`v2_vtk_viewer`) et l'export `.vti` (`v3_export_vti`, relu par ParaView) sont de moi : le tableau 3D leur est passé sans qu'ils dépendent du calcul.

## 20. Merci (M. Lecompagnon)

Remercier, proposer les questions.

---

## À faire avant la soutenance

- **Le sujet demande les slides dans `pres/index.html`** : c'est fait.
- **Répéter en chronométrant.** Objectif : 10 minutes, puis 5 minutes de questions.
- **Préparer la démo VTK** sur la machine de la salle. Les captures de la slide 19 servent de secours.
- **Capture ParaView** : si quelqu'un a ParaView, ouvrir le `.vti` exporté et ajouter la capture sur la slide 19.
- **Lier chaque figure à un script** : elles sont toutes produites par des scripts du dépôt (voir ci-dessous).

## Refaire les figures

Depuis la racine du dépôt :

```sh
# diagrammes (tâches, zooms, architecture, planning)
python3 pres/scripts/diagramme_taches.py
# courbes de convergence
PYTHONPATH=python .venv/bin/python -m jmmm.e1_convergence
# coupe 2D de la densité (slide 8) : pres/images/density_naif_2D.png est suivi dans le dépôt
# S - I (deux panneaux : Simpson, Gauss 18 points)
PYTHONPATH=python .venv/bin/python pres/scripts/figures_ips_prod.py
# captures VTK
PYTHONPATH=python .venv/bin/python -m jmmm.v2_vtk_viewer --save --no-interactive
mv density_3d.png pres/images/v2_vtk.png
PYTHONPATH=python .venv/bin/python -m jmmm.v2_vtk_viewer --save --no-interactive --cut
mv density_3d.png pres/images/v2_vtk_coupe.png
```
