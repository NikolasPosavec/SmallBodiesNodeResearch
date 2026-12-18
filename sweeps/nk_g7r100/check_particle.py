"""
Step 1 of the n x k sweep on the Γ 7°, ρ 100% particle: check the particle.

The particle is shape G07_R100 of the Dec 8 Γ/ρ sweep (sweeps/gamma_rho/settings.csv:
σ 0.153, ν 0.372, degrees 2-20, GS seed 1, 40 rows per octant). This script
  1. reads its mesh, sweeps/gamma_rho/shapes/G07_R100/particle.off (gitignored;
     rebuilt with GS if missing), and checks its sha256 against the one stored in
     the Dec 8 runs' params.json;
  2. rebuilds the mesh with GS in a temporary folder and checks that it comes out
     byte-identical (so the .off file really is that GS setting);
  3. measures Γ (from ν and the degree range, GS's own formula) and ρ (from the
     mesh, about the origin, Ito et al. 2022 Eq. 7) and checks them against the
     targets with the Γ/ρ sweep's tolerances (±2°, ±5 percentage points);
  4. renders it next to the Dec 3 screening particle -> plots/particles.png;
  5. writes particle.json (settings, measured Γ/ρ, mesh sha256) for the sweep.

Usage:
    python3 sweeps/nk_g7r100/check_particle.py
"""

import csv
import hashlib
import json
import sys
import tempfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "docs"))
from render_particles import correlation_angle, draw, make_mesh, read_off, roughness_ratio  # noqa: E402

SHAPE_NAME = "G07_R100"
GR_DIR = REPO / "sweeps" / "gamma_rho"
SETTINGS = GR_DIR / "settings.csv"
MESH = GR_DIR / "shapes" / SHAPE_NAME / "particle.off"
GR_RUN_PARAMS = GR_DIR / "runs" / "x20" / f"{SHAPE_NAME}__water_ice" / "params.json"
SCREEN_MESH = REPO / "screening" / "shape" / "particle.off"
SCREEN_JSON = REPO / "screening" / "shape" / "shape.json"

GAMMA_TOL = 2.0   # deg, as in sweeps/gamma_rho/find_settings.py
RHO_TOL = 5.0     # percentage points

OUT_JSON = HERE / "particle.json"
OUT_PNG = HERE / "plots" / "particles.png"


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def settings_row():
    for row in csv.DictReader(SETTINGS.open()):
        if (row["series"] == "rho" and float(row["target_gamma_deg"]) == 7
                and float(row["target_rho_pct"]) == 100 and row["seed"] == "1"):
            return row
    sys.exit(f"no Γ 7°, ρ 100% row in {SETTINGS}")


def main():
    row = settings_row()
    shape = {"sigma": float(row["sigma"]), "power_law": float(row["nu"]),
             "lmin": int(row["lmin"]), "lmax": int(row["lmax"]), "seed": int(row["seed"]),
             "rows_per_octant": int(row["rows_per_octant"])}
    print(f"settings.csv: {shape}")

    with tempfile.TemporaryDirectory() as tmp:
        rebuilt = Path(tmp) / "gs"
        make_mesh(shape, rebuilt)
        rebuilt_hash = sha256(rebuilt / "particle.off")
        if not MESH.exists():
            MESH.parent.mkdir(parents=True, exist_ok=True)
            MESH.write_bytes((rebuilt / "particle.off").read_bytes())
            print(f"{MESH.relative_to(REPO)} was missing: rebuilt with GS")

    mesh_hash = sha256(MESH)
    dec8_hash = json.loads(GR_RUN_PARAMS.read_text())["mesh_sha256"]
    print(f"mesh sha256            {mesh_hash[:16]}")
    print(f"  Dec 8 runs used      {dec8_hash[:16]}  -> {'same' if mesh_hash == dec8_hash else 'DIFFERENT'}")
    print(f"  GS rebuild today     {rebuilt_hash[:16]}  -> {'same' if mesh_hash == rebuilt_hash else 'DIFFERENT'}")

    verts, faces = read_off(MESH)
    gamma = float(correlation_angle(shape))
    rho = float(roughness_ratio(verts))
    g_ok = bool(abs(gamma - float(row["target_gamma_deg"])) <= GAMMA_TOL)
    r_ok = bool(abs(rho - float(row["target_rho_pct"])) <= RHO_TOL)
    print(f"Γ = {gamma:.2f}° (target {row['target_gamma_deg']}°, ±{GAMMA_TOL:g}) -> {'OK' if g_ok else 'OUT'}")
    print(f"ρ = {rho:.2f}% (target {row['target_rho_pct']}%, ±{RHO_TOL:g}) -> {'OK' if r_ok else 'OUT'}")
    print(f"{len(verts)} vertices, {len(faces)} faces")

    # Screening particle, for the side-by-side render
    s_shape = json.loads(SCREEN_JSON.read_text())
    s_verts, s_faces = read_off(SCREEN_MESH)
    s_gamma, s_rho = correlation_angle(s_shape), roughness_ratio(s_verts)
    print(f"screening particle: Γ = {s_gamma:.1f}°, ρ = {s_rho:.1f}%")

    OUT_PNG.parent.mkdir(parents=True, exist_ok=True)
    lim = max(np.abs(verts).max(), np.abs(s_verts).max())
    fig = plt.figure(figsize=(8, 4.4))
    panels = [
        (s_verts, s_faces, f"Dec 3 screening particle\nΓ ≈ {s_gamma:.0f}°, ρ ≈ {s_rho:.0f}%\n"
                           f"σ {s_shape['sigma']:g}, ν {s_shape['power_law']:g}, "
                           f"degrees {s_shape['lmin']}–{s_shape['lmax']}"),
        (verts, faces, f"This sweep: Γ 7°, ρ 100% particle\nΓ = {gamma:.1f}°, ρ = {rho:.1f}%\n"
                       f"σ {shape['sigma']:g}, ν {shape['power_law']:g}, "
                       f"degrees {shape['lmin']}–{shape['lmax']}"),
    ]
    for i, (v, f, title) in enumerate(panels):
        ax = fig.add_subplot(1, 2, i + 1, projection="3d")
        draw(ax, v, f, lim, title)
        ax.title.set_fontsize(10.5)
    fig.subplots_adjust(left=0, right=1, top=0.86, bottom=0.02, wspace=0)
    fig.savefig(OUT_PNG, dpi=130, facecolor="white")
    plt.close(fig)
    print(f"wrote {OUT_PNG.relative_to(REPO)}")

    info = {"shape_name": SHAPE_NAME, "source": str(SETTINGS.relative_to(REPO)),
            **shape, "gamma_deg": round(gamma, 3), "rho_pct": round(rho, 3),
            "gamma_ok": g_ok, "rho_ok": r_ok,
            "mesh": str(MESH.relative_to(REPO)), "mesh_sha256": mesh_hash,
            "mesh_matches_dec8_runs": mesh_hash == dec8_hash,
            "mesh_matches_gs_rebuild": mesh_hash == rebuilt_hash}
    OUT_JSON.write_text(json.dumps(info, indent=2) + "\n")
    print(f"wrote {OUT_JSON.relative_to(REPO)}")
    if not (g_ok and r_ok and mesh_hash == dec8_hash):
        sys.exit(1)


if __name__ == "__main__":
    main()
