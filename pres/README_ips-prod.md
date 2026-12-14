# Soutenance IPS-PROD : ce qu'il faut dire

Les slides sont dans `pres/ips-prod.html`. Elles ne gardent que des formules, des chiffres, des figures et quelques points courts. Le reste se dit à l'oral, et c'est ici. 17 slides pour 10 minutes, donc environ 35 secondes par slide. Les deux zooms du diagramme des tâches vont vite, les slides de résultats peuvent prendre un peu plus.

Pour ouvrir : `pres/ips-prod.html` dans Firefox, flèches pour avancer, `p` pour le mode présentateur.

Répartition proposée (à changer si besoin) :

- M. Lecompagnon : slides 1 à 8 (sujet, gestion, théorie)
- M. Glessmer : slides 9 à 12 (implémentation, tests, choix)
- M. Helluy : slides 13 à 17 (résultats E et V, fin)

Dans les slides on ne parle pas de "C1, O3..." : les profs ne connaissent pas notre découpage. On parle par groupes, avec les mêmes couleurs partout :

| groupe | couleur | tâches |
|---|---|---|
| socle C++ | gris | bindings Python, correction des `rho_*` |
| intégration numérique | bleu | somme pondérée, Newton-Cotes, Gauss |
| observables | orange | fonctions à intégrer, calcul des observables, numérotation des états, S = I |
| études | violet | convergence, quadrature exacte, représentation HO |
| visualisation | vert | densité 3D, visionneuse VTK, rendu ParaView |

---

## 1. Titre

"On a un noyau atomique dont on connaît la densité rho. Le but de cette partie : en tirer des grandeurs physiques. Toutes s'écrivent comme la formule affichée : une intégrale de rho multipliée par une fonction X. Tout notre travail, c'est de calculer ces intégrales et de vérifier qu'on les calcule bien."

## 2. Le sujet

Reprendre les trois cadres, c'est le sujet tel que vous l'avez donné :

- **Calculer** les quatre observables et la matrice de recouvrement S, avec plusieurs méthodes : rectangles, trapèzes, quadratures, représentation HO.
- **Visualiser** la densité en 3D sur la grille imposée 32 x 32 x 64, avec une visionneuse VTK interactive et un rendu ParaView.
- **Contraintes** : calculs en Python et NumPy uniquement, en réutilisant le code C++ du premier projet via des bindings.

La formule du haut : rho est construite à partir de 374 fonctions de base, avec les paramètres du sujet (N = 14, Q = 1.3).

## 3. Gestion de projet : les tâches (vue complète)

"On a découpé le travail en 15 tâches, rangées en groupes. Chaque colonne est un groupe, chaque flèche veut dire : cette tâche a besoin de celle d'avant. On va zoomer sur la moitié gauche, puis sur la droite."

- les initiales en haut à droite de chaque case : qui l'a faite ; la dernière ligne : le fichier ;
- l'astérisque : la tâche appelle le code C++ ;
- en rouge, le chemin critique : somme pondérée, Newton-Cotes, observables, convergence, soutenance. C'est ce chemin qu'on a fait en priorité.

## 4. Les tâches : socle, intégration, observables (zoom gauche)

- Socle C++ : les bindings, qui permettent d'appeler le code C++ depuis Python, puis la correction des fonctions rho fournies.
- Le socle est une dépendance comme les autres : la numérotation des états (le seul fichier qui importe le C++) en a besoin, et à travers elle le calcul des observables, S = I et la quadrature exacte. La densité 3D en a besoin aussi (flèche du bas).
- Intégration numérique : la somme pondérée sert à tout le reste ; Newton-Cotes et Gauss sont construits dessus.
- Observables : les fonctions à intégrer et la numérotation des 374 états ; puis le calcul des observables et la vérification S = I, qui ont besoin d'une méthode d'intégration.

## 5. Les tâches : études, visualisation, soutenance (zoom droit)

- Études : les courbes de convergence (sur le chemin critique), la quadrature exacte, et la représentation HO en pointillés car elle attend le cours.
- Visualisation : la densité 3D, puis la visionneuse VTK et l'export pour ParaView. Elle ne dépend que du C++, donc elle a avancé en parallèle.
- Tout arrive à la soutenance.

## 6. Gestion de projet : planning

"On a commencé le 18 novembre par les bindings Python. Début décembre, on a corrigé les fonctions rho et découpé le travail en tâches. Ensuite l'intégration et la visionneuse VTK en parallèle, puis les observables et les études. Soutenance le 16 décembre."

- Dates tirées de l'historique Git. Les étapes se chevauchent un peu : la visualisation a avancé en même temps que l'intégration, car elle n'en dépend pas.

- Une tâche = un fichier = une merge request. Ça évite les conflits Git qu'on avait eus en IPS-DEV.
- Les signatures des fonctions ont été écrites et figées avant de coder, pour que chacun puisse avancer sans attendre les autres.
- Chiffres : 21 merge requests, 15 tâches, 39 tests Python.

## 7. Théorie : ce qu'on intègre

- Première ligne : "Chaque fonction de base psi est le produit d'une partie en z (Hermite) et d'une partie en r (Laguerre). On est en coordonnées cylindriques : ça ajoute un facteur r_perp dans toutes les intégrales. Rien ne dépend de l'angle theta, donc l'intégrale sur theta donne 2 pi, ou 0 si les deux fonctions n'ont pas le même m."
- Les formules : "Chaque grandeur devient une intégrale double en r et z."
- Lire les points du bas : <1> nombre de particules, <z> centre, Q20 allongé ou aplati, S = I comme test.

## 8. Théorie : méthodes d'intégration

"Sur ordinateur on remplace l'intégrale par une somme : des valeurs de la fonction fois des poids. Le tableau donne les poids de chaque méthode et la vitesse à laquelle l'erreur diminue quand le pas h diminue : en h, en h^2 ou en h^4."

- Gauss : "Les quadratures de Gauss choisissent elles-mêmes où placer les points. Avec n points, elles sont exactes pour tout polynôme de degré jusqu'à 2n - 1."
- Le bas : "Après un changement de variable, nos fonctions de base sont exactement un polynôme fois une exponentielle. C'est le cadre de Gauss-Hermite en z et de Gauss-Laguerre en r. Donc S peut se calculer exactement."

## 9. Implémentation : architecture

"Un fichier Python par tâche, avec les mêmes couleurs que le diagramme des tâches. Les noms des fichiers sont aussi écrits dans les cases du diagramme des tâches. Trait plein : un fichier en importe un autre. Tirets : ce n'est pas un import, la chose est passée au moment de l'appel."

- Un seul fichier, `o1_nucleus`, importe le code C++. Si le C++ change, on ne modifie qu'un endroit.
- Les fichiers des observables et de S n'importent pas les méthodes d'intégration : on leur passe la méthode en paramètre (tirets). Les deux groupes ont donc pu être codés en même temps.
- Même idée pour la visualisation : la visionneuse VTK et l'export ParaView reçoivent le tableau 3D déjà calculé.
- Les quadratures de Gauss (`c3_quadrature`) ne sont importées que par les tests : la quadrature exacte utilise directement les noeuds et poids de NumPy.
- `aliases` contient les types partagés, importés par presque tous les fichiers (pas de flèche pour ne pas surcharger).

## 10. Implémentation : un seul contrat

"Tout repose sur une convention. Une fonction 2D reçoit l'axe des r et l'axe des z, et renvoie une matrice. Une méthode d'intégration reçoit une telle fonction et les deux axes, et renvoie un nombre."

- compute_observable : 4 lignes. On prend la fonction de l'observable, on la multiplie par rho, on intègre avec la méthode choisie, on multiplie par 2 pi.
- Les deux appels du bas : on change de méthode en changeant un argument.
- rho_ultimate (le code C++) est appelé une seule fois sur toute la grille, pas point par point.

## 11. Tests

"Chaque tâche a ses tests. 39 au total, tous passent. Le tableau dit ce que chaque groupe de tests vérifie." Le détail de chaque test est dans `tests/python/README.md`. Ne pas lire le tableau ligne par ligne : en citer deux ou trois (la grille non carrée des bindings, <1> = trace de rho, les 17 points de Gauss qui échouent exprès), puis donner les trois types de tests :

- **Exactitude** : chaque méthode doit donner le résultat exact sur les polynômes qu'elle sait intégrer (une constante pour les rectangles, une droite pour les trapèzes, un degré 3 pour Simpson...).
- **Référence indépendante** : le nombre de particules par intégration doit être égal à la trace de rho, qu'on lit directement dans le fichier. S doit être l'identité.
- **Pièges** : on teste sur des grilles non carrées, sinon une matrice transposée par erreur passerait inaperçue. Les mauvaises entrées doivent donner une erreur claire.

## 12. Choix

Un tableau par choix :

1. **Taille de la boîte.** "On intègre sur une zone finie. Avec r jusqu'à 10 et z entre -15 et 15, on trouve 259.985 particules au lieu de 260 : il reste de la densité dehors. Avec r jusqu'à 12 et z entre -20 et 20, on trouve 260.000016, comme la trace."
2. **Finesse de la grille.** "Avec Simpson, chaque fois qu'on double le nombre de points, l'erreur sur S est divisée par 16. Il faut 400 x 800 points pour passer sous 1e-6."
3. **Nombre de points de Gauss.** "18 points donnent S = I à 2e-14. Avec 17, l'erreur vaut 1." Explication slide 15.

Le code : "On a dû corriger une incohérence : les méthodes d'intégration passaient des grilles 2D à la fonction, alors que le contrat dit des axes 1D, et le code C++ refusait les grilles 2D. On a aligné le code sur le contrat."

## 13. Résultats E : le tableau du sujet

"C'est le tableau demandé dans le sujet, rempli avec nos valeurs." On a ajouté une colonne Simpson.

- Ligne S : plus la méthode est d'ordre élevé, plus S est proche de l'identité. La quadrature exacte arrive à 2.7e-14, la précision de l'ordinateur. À 14 noeuds, H_14 s'annule sur tous les noeuds de Gauss donc S_aa = 0 pour n_z >= 14 : la quadrature approchée montre une erreur de 1, c'est le piège du "trop peu de noeuds".
- Lignes observables : toutes les méthodes donnent les mêmes chiffres à 4 décimales (1118.11, ~0, 630.78). La quadrature exacte à 20 noeuds est exacte à la précision machine, y compris pour <r_perp>.
- Le point subtil, <r_perp> : en eta = r_perp^2/b_perp^2, le noyau r_perp donne un facteur sqrt(eta), non polynomial, jamais exact en Gauss-Laguerre. En u = r_perp/b_perp, le noyau est polynomial et l'intégrande est paire : on replie [0, +inf) sur R (facteur 1/2) et Gauss-Hermite rend le calcul exact à 20 noeuds (1118.1149).
- Physique : 260 particules, noyau centré (<z> à peu près 0), une particule est en moyenne à 4.3 fm de l'axe, et Q20 positif veut dire que le noyau est allongé le long de z, comme un ballon de rugby.

## 14. Résultats E : convergence

"On calcule la même grandeur avec des pas de plus en plus petits et on trace l'erreur. Les axes sont logarithmiques : une erreur en h^p devient une droite de pente p."

- À gauche, <r_perp> : on retrouve les pentes de la théorie, 1, 2, 2 et 4.
- À droite, Q20 : le rectangle à gauche a une pente 2 et tombe pile sur les trapèzes. Ce n'est pas un bug. Son erreur en h dépend des valeurs de la fonction aux bords, et ici la fonction est presque nulle aux bords. Il ne reste que l'erreur en h^2.

## 15. Résultats E : S = I

"Chaque image est la matrice S - I, 374 x 374. Chaque point est une case. Sombre = proche de 0, jaune = plus grosse erreur."

Oui, la forme est normale, et elle s'explique :

- **les blocs sur la diagonale** : S vaut exactement 0 dès que deux fonctions n'ont pas le même m. On ne calcule même pas ces cases, tout ce qui est hors des blocs est donc à 0.
- **les rayures dans les blocs (Simpson)** : l'erreur n'apparaît que pour les paires dont les n_z ont la même parité. Si les parités sont différentes, le produit des deux fonctions est impair en z, et sur une grille symétrique la somme vaut exactement 0. On l'a vérifié : sur le premier bloc, toutes les erreurs au-dessus de 1e-10 sont des paires de même parité.
- **à droite, Gauss** : 18 x 18 points seulement, et l'erreur est partout au niveau des arrondis de l'ordinateur (1e-16 à 1e-14).
- Les 17 points : les noeuds de Gauss-Hermite à 17 points sont exactement les zéros de la fonction de base la plus haute (n_z = 17). La méthode voit une fonction nulle et trouve 0 au lieu de 1. Il faut donc bien compter les degrés.

## 16. Résultats V : densité 3D avec VTK

"Pour la visualisation, on calcule la densité sur la grille imposée par le sujet, 32 x 32 x 64 points, et on l'affiche avec VTK."

- Calcul : grâce à la symétrie autour de l'axe, on calcule r = sqrt(x^2 + y^2) pour toute la grille et on appelle le code C++ une seule fois.
- À gauche, le noyau entier en rendu volumique : on voit surtout l'enveloppe, peu dense, violette.
- À droite, la même chose avec la moitié x > 0 retirée : on voit l'intérieur. Le cœur est dense (clair), et la densité tombe à 0 sur le bord. Le noyau est un peu plus long le long de z que de large, ce que disait déjà Q20 positif.
- Les axes x, y, z sont affichés en couleur, avec la barre de couleur de rho en fm^-3.
- Faire la démo en direct si possible : rotation à la souris, zoom, et l'option de coupe.
- Le même tableau 3D est exporté en `.vti`, le format que ParaView sait lire.

## 17. Merci

Remercier, proposer les questions.

---

## À faire avant la soutenance

- **Le sujet demande les slides dans `pres/index.html`, sur la branche `master`.** Il faudra renommer `ips-prod.html` en `index.html` (ou copier son contenu) avant la date limite.
- **Répéter en chronométrant.** Objectif : 10 minutes, puis 5 minutes de questions.
- **Préparer la démo VTK** sur la machine de la salle. Les captures de la slide 16 servent de secours.
- **Capture ParaView** : si quelqu'un a ParaView, ouvrir le `.vti` exporté et ajouter la capture sur la slide 16.
- **Lier chaque figure à un commit** : elles sont toutes produites par des scripts du dépôt.

## Refaire les figures

Depuis la racine du dépôt :

```sh
# courbes de convergence
PYTHONPATH=python tests/python/venv/bin/python -m jmmm.e1_convergence
# coupes 2D, S - I
PYTHONPATH=python tests/python/venv/bin/python pres/scripts/figures_ips_prod.py
# captures VTK
PYTHONPATH=python tests/python/venv/bin/python -m jmmm.v2_vtk_viewer --save --no-interactive
mv density_3d.png pres/images/v2_vtk.png
PYTHONPATH=python tests/python/venv/bin/python -m jmmm.v2_vtk_viewer --save --no-interactive --cut
mv density_3d.png pres/images/v2_vtk_coupe.png
# diagrammes (tâches, planning, architecture)
python3 pres/scripts/diagramme_taches.py
```
