"""
Diagrammes de la présentation IPS-PROD.

Depuis la racine du dépôt :
    python3 pres/scripts/diagramme_taches.py

Produit dans pres/images/ :
    taches_ips_prod.svg           diagramme des tâches complet
    taches_ips_prod_gauche.svg    zoom : socle C++, intégration, observables
    taches_ips_prod_droite.svg    zoom : études, visualisation, soutenance
    architecture_ips_prod.svg     imports entre les modules Python
    planning_ips_prod.svg         planning
"""
from html import escape

POLICE = "Liberation Sans, Arial, Helvetica, sans-serif"
MONO = "Liberation Mono, Courier New, monospace"
TEXTE = "#222222"
SOUS = "#555555"
TRAIT = "#444444"
FLECHE = "#555555"
ROUGE = "#b03a2e"            # chemin critique

# fond pâle de chaque groupe (le texte reste gris foncé partout)
FOND = {
    "socle": "#e6e6e6",
    "integ": "#dde8f3",
    "obs":   "#f6e7d3",
    "etude": "#ebe1f0",
    "visu":  "#e0eedf",
    "sout":  "#f4dede",
}
CADRE = {
    "socle": "#8a8a8a",
    "integ": "#6f8fb0",
    "obs":   "#b8925f",
    "etude": "#94789f",
    "visu":  "#73956f",
    "sout":  "#a86b6b",
}

W, H = 1200, 720
NW, NH = 200, 64             # taille d'une tâche
COUPE = 755                  # abscisse de la coupure entre les deux zooms

# (identifiant, groupe, x, y centre, titre, détail, fichier, initiales, en attente)
TACHES = [
    ("bind", "socle", 20, 130, "Bindings Python", "rPart, zPart, rho_ultimate", "bindings/density_simulation.i", "MH", False),
    ("b0",   "socle", 20, 290, "Correction des rho_*", "orientation, paramètres", "src/simulation.cpp", "ML", False),
    ("c1", "integ", 260, 110, "Somme pondérée", "sum w_i f(x_i)", "c1_weighted_sum.py", "MG", False),
    ("c2", "integ", 260, 230, "Newton-Cotes", "rectangles, trapèzes, Simpson", "c2_newton_cotes.py", "MG", False),
    ("c3", "integ", 260, 350, "Quadratures de Gauss", "Legendre, Laguerre, Hermite", "c3_quadrature.py", "MG", False),
    ("o2", "obs", 520, 110, "Fonctions à intégrer", "r_perp, z, Q20", "o2_o3_observables.py", "ML", False),
    ("o3", "obs", 520, 200, "Calcul des observables", "<1>, <r_perp>, <z>, <Q20>", "o2_o3_observables.py", "ML", False),
    ("o1", "obs", 520, 290, "Numérotation des états", "374 états (m, n, n_z)", "o1_nucleus.py", "ML", False),
    ("o4", "obs", 520, 380, "Vérifier S = I", "recouvrement de la base", "o4_overlap.py", "ML", False),
    ("e1", "etude", 780, 200, "Courbes de convergence", "ordres 1, 2, 2, 4", "e1_convergence.py", "ML", False),
    ("e3", "etude", 780, 290, "Représentation HO", "après le cours", "", "", True),
    ("e2", "etude", 780, 380, "Quadrature exacte", "Gauss-Hermite x Laguerre", "e2_exact_quadrature.py", "ML", False),
    ("v1", "visu", 780, 515, "Densité 3D", "grille 32 x 32 x 64", "v1_density3d.py", "MH", False),
    ("v2", "visu", 780, 595, "Visionneuse VTK", "interactive", "v2_vtk_viewer.py", "MH", False),
    ("v3", "visu", 780, 675, "Rendu ParaView", "export .vti", "v3_export_vti.py", "MH", False),
]
CRITIQUE = {"c1", "c2", "o3", "e1"}
APPELLE_BINDINGS = {"o1", "o3", "o4", "v1", "e2"}


# ---------- briques de dessin ----------

def entete(x, y, w, h):
    return [f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" '
            f'viewBox="{x} {y} {w} {h}" font-family="{POLICE}">',
            '<defs>'
            f'<marker id="fg" markerUnits="userSpaceOnUse" markerWidth="8" markerHeight="6" '
            f'refX="8" refY="3" orient="auto"><path d="M0,0 L8,3 L0,6 z" fill="{FLECHE}"/></marker>'
            f'<marker id="fr" markerUnits="userSpaceOnUse" markerWidth="8" markerHeight="6" '
            f'refX="8" refY="3" orient="auto"><path d="M0,0 L8,3 L0,6 z" fill="{ROUGE}"/></marker>'
            '</defs>',
            f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="#ffffff"/>']


def fleche(points, couleur=FLECHE, tirets=False, epais=1.2):
    pts = " ".join(f"{x},{y}" for x, y in points)
    dash = ' stroke-dasharray="5,4"' if tirets else ""
    marque = "fr" if couleur == ROUGE else "fg"
    return (f'<polyline points="{pts}" fill="none" stroke="{couleur}" stroke-width="{epais}"'
            f'{dash} marker-end="url(#{marque})"/>')


def ligne(points, couleur=FLECHE, epais=1.2):
    pts = " ".join(f"{x},{y}" for x, y in points)
    return f'<polyline points="{pts}" fill="none" stroke="{couleur}" stroke-width="{epais}"/>'


def texte(x, y, contenu, taille=13, couleur=TEXTE, ancre="middle", police=POLICE):
    return (f'<text x="{x}" y="{y}" text-anchor="{ancre}" font-size="{taille}" '
            f'font-family="{police}" fill="{couleur}">{escape(contenu)}</text>')


def tache(t):
    ident, groupe, x, y, titre, detail, fichier, init, attente = t
    h = 84 if ident == "bind" else NH
    w = 190 if groupe == "socle" else NW
    top = y - h / 2
    critique = ident in CRITIQUE
    trait = ROUGE if critique else TRAIT
    dash = ' stroke-dasharray="5,4"' if attente else ""
    s = [f'<rect x="{x}" y="{top}" width="{w}" height="{h}" fill="{FOND[groupe]}" '
         f'stroke="{trait}" stroke-width="{1.8 if critique else 0.8}"{dash}/>']
    s.append(texte(x + w / 2, y - 9, titre, 14))
    s.append(texte(x + w / 2, y + 8, detail, 11, SOUS))
    if fichier:
        s.append(texte(x + w / 2, y + 24, fichier, 10, SOUS, police=MONO))
    if init:
        s.append(texte(x + w - 5, top + 12, init, 9, SOUS, "end"))
    if ident in APPELLE_BINDINGS:
        s.append(texte(x + 5, top + 13, "*", 13, SOUS, "start"))
    return "\n".join(s)


def bande(x, y, w, h, groupe, titre):
    return (f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{FOND[groupe]}" '
            f'fill-opacity="0.35" stroke="{CADRE[groupe]}" stroke-width="0.8"/>\n'
            + texte(x + 8, y + 16, titre, 13, TEXTE, "start"))


# ---------- diagramme des tâches ----------

def contenu_taches():
    s = []
    # groupes
    s.append(bande(10, 50, 220, 395, "socle", "Socle C++"))
    s.append(bande(250, 50, 230, 395, "integ", "Intégration numérique"))
    s.append(bande(510, 50, 230, 395, "obs", "Observables"))
    s.append(bande(770, 50, 230, 395, "etude", "Études"))
    s.append(bande(770, 460, 230, 250, "visu", "Visualisation"))
    s.append(f'<rect x="1030" y="50" width="150" height="660" fill="{FOND["sout"]}" '
             f'stroke="{CADRE["sout"]}" stroke-width="0.8"/>')
    s.append(texte(1105, 375, "Soutenance", 16))
    s.append(texte(1105, 395, "10 min", 11, SOUS))

    # flèches
    s.append(fleche([(115, 172), (115, 258)]))                                 # bindings -> rho_*
    # le socle alimente tout ce qui appelle le C++ : numérotation, puis densité 3D
    s.append(fleche([(210, 290), (520, 290)]))                                 # rho_* -> numérotation
    s.append(fleche([(620, 258), (620, 236)]))                                 # numérotation -> calcul
    s.append(fleche([(115, 322), (115, 460), (760, 460), (760, 505), (780, 505)]))  # rho_* -> densité 3D
    s.append(fleche([(360, 142), (360, 198)], ROUGE, epais=1.8))               # somme -> NC
    s.append(fleche([(260, 110), (252, 110), (252, 350), (260, 350)]))         # somme -> Gauss
    s.append(ligne([(460, 230), (490, 230)], ROUGE, 1.8))                      # NC -> bus
    s.append(ligne([(460, 350), (490, 350)]))                                  # Gauss -> bus
    s.append(ligne([(490, 230), (490, 380)]))
    s.append(fleche([(490, 230), (490, 200), (520, 200)], ROUGE, epais=1.8))   # -> observables
    s.append(fleche([(490, 380), (520, 380)]))                                 # -> S = I
    s.append(fleche([(620, 142), (620, 168)]))                                 # fonctions -> calcul
    s.append(fleche([(620, 322), (620, 348)]))                                 # numérotation -> S
    s.append(fleche([(720, 200), (780, 200)], ROUGE, epais=1.8))               # -> convergence
    s.append(fleche([(720, 380), (780, 380)]))                                 # -> quadrature exacte
    s.append(fleche([(750, 380), (750, 215), (780, 215)]))                     # S -> convergence
    s.append(fleche([(980, 200), (1030, 200)], ROUGE, epais=1.8))              # -> soutenance
    s.append(fleche([(980, 290), (1030, 290)], tirets=True))
    s.append(fleche([(980, 380), (1030, 380)]))
    s.append(fleche([(880, 547), (880, 563)]))                                 # densité -> VTK
    s.append(fleche([(780, 530), (770, 530), (770, 675), (780, 675)]))         # densité -> ParaView
    s.append(fleche([(980, 595), (1030, 595)]))
    s.append(fleche([(980, 675), (1030, 675)]))

    for t in TACHES:
        s.append(tache(t))

    # légende, sous le socle
    s.append(texte(20, 495, "* appelle les bindings", 11, SOUS, "start"))
    s.append(f'<line x1="20" y1="510" x2="55" y2="510" stroke="{ROUGE}" stroke-width="1.8"/>')
    s.append(texte(62, 514, "chemin critique", 11, SOUS, "start"))
    s.append(f'<line x1="20" y1="530" x2="55" y2="530" stroke="{TRAIT}" stroke-width="0.8" '
             f'stroke-dasharray="5,4"/>')
    s.append(texte(62, 534, "en attente", 11, SOUS, "start"))
    s.append(texte(20, 562, "MG  M. Glessmer", 11, SOUS, "start"))
    s.append(texte(20, 579, "MH  M. Helluy", 11, SOUS, "start"))
    s.append(texte(20, 596, "ML  M. Lecompagnon", 11, SOUS, "start"))
    return s


def svg_taches(x=0, y=40, w=W, h=H - 30):
    s = entete(x, y, w, h) + contenu_taches()
    s.append("</svg>")
    return "\n".join(s)


# ---------- architecture ----------

def boite(x, y, w, h, groupe, titre, detail=""):
    s = [f'<rect x="{x}" y="{y - h / 2}" width="{w}" height="{h}" fill="{FOND[groupe]}" '
         f'stroke="{TRAIT}" stroke-width="0.8"/>']
    if detail:
        s.append(texte(x + w / 2, y - 3, titre, 14, police=MONO if groupe != "sout" else POLICE))
        s.append(texte(x + w / 2, y + 13, detail, 10, SOUS))
    else:
        s.append(texte(x + w / 2, y + 5, titre, 14, police=MONO if groupe != "sout" else POLICE))
    return "\n".join(s)


def coude(x1, y1, x2, y2, tirets=False):
    xm = (x1 + x2) / 2
    return fleche([(x1, y1), (xm, y1), (xm, y2), (x2, y2)], tirets=tirets)


def svg_architecture():
    """Imports réels entre les modules de python/jmmm (vérifiés avec grep)."""
    w, h = 1000, 490
    bw, bh = 200, 44
    s = entete(0, 0, w, h)
    m = {
        "ds":  (20, 150, "socle", "density_simulation", "module C++ (SWIG)"),
        "o1":  (270, 150, "socle", "o1_nucleus", "seul à importer le C++"),
        "c1":  (20, 375, "integ", "c1_weighted_sum", ""),
        "c2":  (270, 330, "integ", "c2_newton_cotes", ""),
        "c3":  (270, 420, "integ", "c3_quadrature", "utilisé par les tests"),
        "v1":  (520, 30, "visu", "v1_density3d", ""),
        "e2":  (520, 100, "etude", "e2_exact_quadrature", "Gauss de NumPy"),
        "o4":  (520, 170, "obs", "o4_overlap", ""),
        "o23": (520, 240, "obs", "o2_o3_observables", ""),
        "v2":  (780, 30, "visu", "v2_vtk_viewer", ""),
        "v3":  (780, 100, "visu", "v3_export_vti", ""),
        "e1":  (780, 285, "etude", "e1_convergence", ""),
    }
    for a, b in [("ds", "o1"), ("o1", "v1"), ("o1", "e2"), ("o1", "o4"), ("o1", "o23"),
                 ("c1", "c2"), ("c1", "c3")]:
        s.append(coude(m[a][0] + bw, m[a][1], m[b][0], m[b][1]))
    s.append(fleche([(720, 240), (750, 240), (750, 285), (780, 285)]))
    s.append(fleche([(470, 330), (750, 330), (750, 285), (780, 285)]))
    # passé à l'exécution
    s.append(fleche([(470, 320), (482, 320), (482, 240), (520, 240)], tirets=True))
    s.append(fleche([(482, 240), (482, 170), (520, 170)], tirets=True))
    s.append(fleche([(720, 30), (780, 30)], tirets=True))
    s.append(fleche([(750, 30), (750, 100), (780, 100)], tirets=True))
    for x, y, g, nom, det in m.values():
        s.append(boite(x, y, bw, bh, g, nom, det))
    s.append(f'<rect x="520" y="398" width="200" height="44" fill="#ffffff" stroke="{TRAIT}" '
             f'stroke-width="0.8" stroke-dasharray="4,3"/>')
    s.append(texte(620, 417, "aliases", 14, police=MONO))
    s.append(texte(620, 433, "types Function2D, Integrator2D", 10, SOUS))
    s.append(f'<line x1="780" y1="400" x2="815" y2="400" stroke="{FLECHE}" stroke-width="1.2"/>')
    s.append(texte(822, 404, "import", 11, SOUS, "start"))
    s.append(f'<line x1="780" y1="422" x2="815" y2="422" stroke="{FLECHE}" stroke-width="1.2" '
             f'stroke-dasharray="5,4"/>')
    s.append(texte(822, 426, "passé à l'exécution", 11, SOUS, "start"))
    s.append(texte(780, 448, "(intégrateur en paramètre,", 10, SOUS, "start"))
    s.append(texte(780, 462, "tableau 3D de la densité)", 10, SOUS, "start"))
    s.append("</svg>")
    return "\n".join(s)


# ---------- planning ----------

def svg_planning():
    w, h = 1000, 90
    s = entete(0, 0, w, h)
    # dates réelles, d'après git log ; soutenance le mercredi 16 décembre
    etapes = [("socle", "18 - 25 nov.", "bindings Python"),
              ("socle", "2 - 8 déc.", "correction des rho_*, tâches"),
              ("integ", "9 - 13 déc.", "intégration, visionneuse VTK"),
              ("obs", "12 - 15 déc.", "observables, études, rendu"),
              ("sout", "16 déc.", "soutenance")]
    bw = 170
    for i, (g, date, quoi) in enumerate(etapes):
        x = 10 + i * 200
        s.append(f'<rect x="{x}" y="20" width="{bw}" height="50" fill="{FOND[g]}" '
                 f'stroke="{TRAIT}" stroke-width="0.8"/>')
        s.append(texte(x + bw / 2, 41, date, 14))
        s.append(texte(x + bw / 2, 58, quoi, 11, SOUS))
        if i < len(etapes) - 1:
            s.append(fleche([(x + bw, 45), (x + 200, 45)]))
    s.append("</svg>")
    return "\n".join(s)


if __name__ == "__main__":
    fichiers = {
        "taches_ips_prod": svg_taches(),
        "taches_ips_prod_gauche": svg_taches(0, 40, COUPE, H - 30),
        "taches_ips_prod_droite": svg_taches(COUPE, 40, W - COUPE, H - 30),
        "architecture_ips_prod": svg_architecture(),
        "planning_ips_prod": svg_planning(),
    }
    for nom, contenu in fichiers.items():
        with open(f"pres/images/{nom}.svg", "w", encoding="utf-8") as f:
            f.write(contenu)
