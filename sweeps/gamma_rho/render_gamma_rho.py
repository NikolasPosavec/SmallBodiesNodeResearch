"""
Build and render the Γ/ρ sweep particles (settings from find_settings.py).

For every row of settings.csv this runs GS into sweeps/gamma_rho/shapes/<name>/
(GS-input.in + particle.off: these are the meshes sirismp will use), then draws:

  plots/particles_grid.png
      Ito, Kolokolova et al. (2022) layout: left column the Γ series
      (Γ = 7 ... 50°, ρ ≈ 80%), right column the ρ series (Γ = 7°,
      ρ = 10 ... 100%). All panels at the same scale.
  plots/gamma50_origin_vs_centroid.png
      the two Γ = 50° candidates side by side: σ tuned so that ρ measured from
      the origin is 80% ("origin ρ"), and σ tuned so that ρ measured from the
      volume centroid is ~80% ("centroid ρ"). Each is drawn centred on its
      volume centroid.

Each panel shows the Γ and ρ obtained and whether they are within tolerance
(Γ ±2°, ρ ±5%). Drawing uses docs/render_particles.py.

Usage:
    python3 sweeps/gamma_rho/find_settings.py      # first, writes settings.csv
    python3 sweeps/gamma_rho/render_gamma_rho.py
"""

import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "docs"))
sys.path.insert(0, str(HERE))
from render_particles import draw, make_mesh  # noqa: E402
from find_settings import volume_centroid  # noqa: E402

SETTINGS = HERE / "settings.csv"
SHAPES = HERE / "shapes"
PLOTS = HERE / "plots"


def shape_name(row):
    name = f"G{int(row['target_gamma_deg']):02d}_R{int(float(row['target_rho_pct'])):03d}"
    return name + ("_centroid" if row["rho_measured_from"] == "centroid" else "")


def shape_dict(row):
    return {"sigma": float(row["sigma"]), "power_law": float(row["nu"]),
            "lmin": int(row["lmin"]), "lmax": int(row["lmax"]), "seed": int(row["seed"]),
            "rows_per_octant": int(row["rows_per_octant"])}


def panel_title(row, rho_label="ρ"):
    ok = row["gamma_ok"] == "True" and row["rho_ok"] == "True"
    return (f"Γ = {float(row['gamma_deg']):.1f}°,  {rho_label} = {float(row['rho_pct']):.1f}%"
            f"   [{'in tolerance' if ok else 'OUT OF TOLERANCE'}]\n"
            f"σ {row['sigma']}, ν {row['nu']}, degrees {row['lmin']}–{row['lmax']}")


def main():
    rows = list(csv.DictReader(SETTINGS.open()))
    meshes = {}
    for row in rows:
        name = shape_name(row)
        if name not in meshes:
            meshes[name] = make_mesh(shape_dict(row), SHAPES / name)
            print(f"mesh {name}: {len(meshes[name][1])} faces")
    PLOTS.mkdir(exist_ok=True)

    # --- grid: Γ column | ρ column ---
    gamma_rows = [r for r in rows if r["series"] == "gamma"]
    rho_rows = [r for r in rows if r["series"] == "rho"]
    lim = max(np.abs(meshes[shape_name(r)][0]).max() for r in gamma_rows + rho_rows)
    n = max(len(gamma_rows), len(rho_rows))
    fig = plt.figure(figsize=(9, 4.1 * n))
    for col, (series_rows, head) in enumerate([
            (gamma_rows, "Γ series  (ρ ≈ 80%, from origin)"),
            (rho_rows, "ρ series  (Γ = 7°)")]):
        for i, row in enumerate(series_rows):
            ax = fig.add_subplot(n, 2, 2 * i + col + 1, projection="3d")
            verts, faces = meshes[shape_name(row)]
            draw(ax, verts, faces, lim, panel_title(row))
            if i == 0:
                ax.text2D(0.5, 1.22, head, transform=ax.transAxes, ha="center",
                          fontsize=13, weight="bold")
    fig.suptitle("Gaussian particles in the parameters of Ito, Kolokolova et al. (2022)\n"
                 "GS seed 1, 40 rows/octant, same scale; Γ tolerance ±2°, ρ ±5%",
                 fontsize=12, y=0.995)
    fig.subplots_adjust(top=0.955, hspace=0.35, wspace=0.05)
    out = PLOTS / "particles_grid.png"
    fig.savefig(out, dpi=110, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"wrote {out.relative_to(REPO)}")

    # --- Γ = 50°: origin-ρ vs centroid-ρ ---
    pair = [(r, lab) for r in rows if int(r["target_gamma_deg"]) == 50
            for lab in [("origin ρ" if r["rho_measured_from"] == "origin" else "centroid ρ")]]
    fig = plt.figure(figsize=(10, 5.6))
    for i, (row, lab) in enumerate(pair):
        verts, faces = meshes[shape_name(row)]
        verts = verts - volume_centroid(verts, faces)
        ax = fig.add_subplot(1, 2, i + 1, projection="3d")
        other = "rho_centroid_pct" if lab == "origin ρ" else "rho_origin_pct"
        other_lab = "centroid ρ" if lab == "origin ρ" else "origin ρ"
        draw(ax, verts, faces, np.abs(verts).max(),
             panel_title(row, rho_label=lab)
             + f"\n({other_lab} = {row[other]}%, centroid {row['centroid_offset_pct']}% of mean R "
               "from origin)")
        ax.text2D(0.5, 1.33, lab, transform=ax.transAxes, ha="center", fontsize=14,
                  weight="bold")
    fig.suptitle("Γ = 50° (degrees 1–20): which ρ? Each drawn centred on its volume centroid, "
                 "own scale", fontsize=11, y=1.12)
    out = PLOTS / "gamma50_origin_vs_centroid.png"
    fig.savefig(out, dpi=130, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"wrote {out.relative_to(REPO)}")


if __name__ == "__main__":
    main()
