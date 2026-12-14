"""
Figures de la présentation IPS-PROD (pres/ips-prod.html).

Depuis la racine du dépôt :
    PYTHONPATH=python tests/python/venv/bin/python pres/scripts/figures_ips_prod.py

Produit :
    pres/images/s_moins_i.png   log10 |S - I| avec Simpson (O4) et Gauss (E2)

Les courbes de convergence (E1) sont faites par python -m jmmm.e1_convergence.
Les captures VTK (V2) sont faites par la visionneuse elle-même, depuis la racine :
    PYTHONPATH=python tests/python/venv/bin/python -m jmmm.v2_vtk_viewer --save --no-interactive
    mv density_3d.png pres/images/v2_vtk.png
    PYTHONPATH=python tests/python/venv/bin/python -m jmmm.v2_vtk_viewer --save --no-interactive --cut
    mv density_3d.png pres/images/v2_vtk_coupe.png
"""
import numpy as np
import matplotlib.pyplot as plt

from jmmm import o1_nucleus as nucleus
from jmmm import o4_overlap, e2_exact_quadrature
from jmmm import c2_newton_cotes as newton_cotes


def matrice_s(basis, calcul):
    S = np.zeros((374, 374))
    for a in range(374):
        for b in range(a, 374):
            S[a, b] = S[b, a] = calcul(a, b)
    return S


def figure_s(path):
    basis = nucleus.load_basis()
    rs = np.linspace(0.0, 15.0, 201)
    zs = np.linspace(-25.0, 25.0, 401)

    S_simpson = matrice_s(basis, lambda a, b: o4_overlap.compute_overlap(
        basis, a, b, rs, zs, newton_cotes.integrate_simpson_2d))
    S_gauss = matrice_s(basis, lambda a, b: e2_exact_quadrature.compute_overlap_exact(
        basis, a, b, 18))

    fig, axes = plt.subplots(1, 2, figsize=(10, 4.5), layout="constrained")
    for ax, S, titre in ((axes[0], S_simpson, "Simpson 200 x 400"),
                         (axes[1], S_gauss, "Gauss 18 points")):
        err = np.abs(S - np.eye(374))
        im = ax.imshow(np.log10(err + 1e-17), cmap="viridis", vmin=-17, vmax=-5)
        ax.set_title(f"{titre} : max = {err.max():.0e}")
        ax.set_xlabel("b")
        ax.set_ylabel("a")
    fig.colorbar(im, ax=axes, label="log10 |S - I|")
    fig.savefig(path, dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    figure_s("pres/images/s_moins_i.png")
