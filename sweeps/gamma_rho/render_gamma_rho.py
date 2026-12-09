"""
Build and render the Γ/ρ sweep particles (settings from find_settings.py).

For every row of settings.csv this runs GS into sweeps/gamma_rho/shapes/<name>/
(GS-input.in + particle.off: these are the meshes sirismp will use), then draws:

  plots/yardstick_particles.png
      the Γ 7°, ρ 80% particle with GS seeds 1, 2, 3 (σ re-tuned per seed).
  plots/particles_grid.png
      Ito, Kolokolova et al. (2022) layout: left column the Γ series
      (Γ = 7 ... 50°, ρ ≈ 80%), right column the ρ series (Γ = 7°,
      ρ = 10 ... 100%). All panels at the same scale.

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
from render_particles import draw, gs_input_text, make_mesh, read_off  # noqa: E402

SETTINGS = HERE / "settings.csv"
SHAPES = HERE / "shapes"
PLOTS = HERE / "plots"


def shape_name(row):
    name = f"G{int(row['target_gamma_deg']):02d}_R{int(float(row['target_rho_pct'])):03d}"
    return name + (f"_seed{row['seed']}" if int(row["seed"]) != 1 else "")


def shape_dict(row):
    return {"sigma": float(row["sigma"]), "power_law": float(row["nu"]),
            "lmin": int(row["lmin"]), "lmax": int(row["lmax"]), "seed": int(row["seed"]),
            "rows_per_octant": int(row["rows_per_octant"])}


def panel_title(row):
    ok = row["gamma_ok"] == "True" and row["rho_ok"] == "True"
    return (f"Γ = {float(row['gamma_deg']):.1f}°,  ρ = {float(row['rho_pct']):.1f}%"
            f"   [{'in tolerance' if ok else 'OUT OF TOLERANCE'}]\n"
            f"σ {row['sigma']}, ν {row['nu']}, degrees {row['lmin']}–{row['lmax']}")


def main():
    rows = list(csv.DictReader(SETTINGS.open()))
    meshes = {}
    for row in rows:
        name = shape_name(row)
        if name in meshes:
            continue
        mesh = SHAPES / name / "particle.off"
        gs_in = SHAPES / name / "GS-input.in"
        # Existing meshes are only read (sirismp runs may be copying them);
        # GS is rerun only if the mesh is missing or its settings changed.
        if mesh.exists() and gs_in.exists() and gs_in.read_text() == gs_input_text(
                {"rows_per_octant": 30, **shape_dict(row)}):
            meshes[name] = read_off(mesh)
        else:
            meshes[name] = make_mesh(shape_dict(row), SHAPES / name)
            print(f"mesh {name}: {len(meshes[name][1])} faces (GS run)")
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
                ax.text2D(0.5, 1.17, head, transform=ax.transAxes, ha="center",
                          fontsize=13, weight="bold")
    fig.suptitle("Gaussian particles in the parameters of Ito, Kolokolova et al. (2022)\n"
                 "GS seed 1, 40 rows/octant, same scale; Γ tolerance ±2°, ρ ±5%",
                 fontsize=12, y=0.995)
    fig.subplots_adjust(top=0.94, hspace=0.35, wspace=0.05)
    out = PLOTS / "particles_grid.png"
    fig.savefig(out, dpi=110, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"wrote {out.relative_to(REPO)}")

    # --- yardstick: Γ 7°, ρ 80% with GS seeds 1, 2, 3 ---
    yard = [r for r in rows if r["series"] == "gamma" and int(r["target_gamma_deg"]) == 7]
    yard += [r for r in rows if r["series"] == "yardstick"]
    if len(yard) > 1:
        lim = max(np.abs(meshes[shape_name(r)][0]).max() for r in yard)
        fig = plt.figure(figsize=(4.5 * len(yard), 5))
        for i, row in enumerate(yard):
            ax = fig.add_subplot(1, len(yard), i + 1, projection="3d")
            verts, faces = meshes[shape_name(row)]
            draw(ax, verts, faces, lim, f"GS seed {row['seed']}\n" + panel_title(row))
        fig.suptitle("Yardstick: same statistics (Γ = 7°, ρ ≈ 80%), different random particles; "
                     "same scale", fontsize=12, y=1.02)
        out = PLOTS / "yardstick_particles.png"
        fig.savefig(out, dpi=120, bbox_inches="tight", facecolor="white")
        plt.close(fig)
        print(f"wrote {out.relative_to(REPO)}")


if __name__ == "__main__":
    main()
