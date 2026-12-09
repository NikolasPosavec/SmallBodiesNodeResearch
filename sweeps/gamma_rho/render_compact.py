"""
Compact version of plots/particles_grid.png for documents: the same particles in
two rows (Γ series on top, ρ series below), labelled only with the Γ and ρ
obtained. Reads the meshes built by render_gamma_rho.py; never rebuilds them.

Usage:
    python3 sweeps/gamma_rho/render_compact.py     # writes plots/particles_compact.png
"""

import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from render_gamma_rho import PLOTS, REPO, SETTINGS, SHAPES, shape_name
from render_particles import draw, read_off


def main():
    rows = list(csv.DictReader(SETTINGS.open()))
    series = [("Γ series, ρ ≈ 80%", [r for r in rows if r["series"] == "gamma"]),
              ("ρ series, Γ = 7°", [r for r in rows if r["series"] == "rho"])]
    meshes = {shape_name(r): read_off(SHAPES / shape_name(r) / "particle.off")
              for _, rs in series for r in rs}
    lim = max(np.abs(v).max() for v, _ in meshes.values())
    ncol = max(len(rs) for _, rs in series)
    fig = plt.figure(figsize=(2.3 * ncol, 5.4))
    for i, (head, rs) in enumerate(series):
        for j, r in enumerate(rs):
            ax = fig.add_subplot(2, ncol, i * ncol + j + 1, projection="3d")
            verts, faces = meshes[shape_name(r)]
            draw(ax, verts, faces, lim,
                 f"Γ {float(r['gamma_deg']):.0f}°, ρ {float(r['rho_pct']):.0f}%")
            ax.title.set_fontsize(12)
        fig.text(0.01, 0.97 - 0.49 * i, head, fontsize=13, weight="bold", va="top")
    fig.subplots_adjust(left=0, right=1, top=0.9, bottom=0.02, wspace=0, hspace=0.25)
    out = PLOTS / "particles_compact.png"
    fig.savefig(out, dpi=110, facecolor="white")
    plt.close(fig)
    print(f"wrote {out.relative_to(REPO)}")


if __name__ == "__main__":
    main()
