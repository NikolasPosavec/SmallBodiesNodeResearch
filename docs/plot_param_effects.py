"""
Plot how each Gaussian-shape parameter changes the scattering
(runs from screening/run_param_effects.py).

Writes to docs/img/:
  - param_effects_pol.png   -S12/S11 vs angle, one panel per parameter
  - param_effects_s11.png   S11 vs angle (log), same layout
and screening/param_effects/summary.csv: per case Gamma, rho, max polarization
and its angle, and the rms difference from the screening particle over 10-170 deg.

Usage:
    python3 docs/plot_param_effects.py
"""

import csv
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / "docs"))
sys.path.insert(0, str(REPO / "screening"))
from render_particles import correlation_angle, read_off, roughness_ratio  # noqa: E402
from run_param_effects import CASES, MATERIAL, OUT  # noqa: E402
from run_screening import safe_name  # noqa: E402

IMG_DIR = REPO / "docs" / "img"
RAMP = ["#86b6ef", "#5598e7", "#2a78d6", "#1c5cab", "#0d366b"]   # ordinal, light -> dark
BLUE, ORANGE, GREY = "#2a78d6", "#eb6834", "#b4b2ab"
INK, MUTED = "#2b2b29", "#6b6a66"

plt.rcParams.update({
    "font.size": 10,
    "axes.edgecolor": MUTED, "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": "#e6e5e1", "grid.linewidth": 0.6,
    "legend.frameon": False,
})

LEGEND_LOC = {"pol": "upper left", "s11": "upper right"}

# panel title, parameter label, ordered cases (all include the baseline)
PANELS = [
    ("σ (overall irregularity)", "σ", "sigma", ["sigma_0.01", "sigma_0.1", "baseline", "sigma_0.3"]),
    ("ν (power-law index)", "ν", "power_law", ["nu_1", "nu_2", "baseline", "nu_6"]),
    ("l_min (largest deformation)", "l_min", "lmin", ["lmin_1", "baseline", "lmin_4"]),
    ("l_max (smallest bumps)", "l_max", "lmax", ["lmax_5", "baseline", "lmax_20"]),
]


def load(case):
    d = OUT / case
    shape = json.loads((d / "shape" / "shape.json").read_text())
    shape = shape.get("shape", shape)
    verts, _ = read_off(d / "shape" / "particle.off")
    out = np.loadtxt(d / "runs" / safe_name(MATERIAL) / "outputS.out")
    params = json.loads((d / "runs" / safe_name(MATERIAL) / "params.json").read_text())
    with np.errstate(divide="ignore", invalid="ignore"):
        pol = -out[:, 2] / out[:, 1]
    return {"case": case, "shape": shape, "gamma": correlation_angle(shape),
            "rho": roughness_ratio(verts), "theta": out[:, 0], "s11": out[:, 1], "pol": pol,
            "nrays": params.get("nrays"), "nbins": params.get("nbins")}


def ramp_colors(n):
    idx = np.round(np.linspace(0, len(RAMP) - 1, n)).astype(int)
    return [RAMP[i] for i in idx]


def rms_diff(a, b):
    m = (a["theta"] >= 10) & (a["theta"] <= 170)
    return float(np.sqrt(np.nanmean((a["pol"][m] - b["pol"][m]) ** 2)))


def plot(runs, which, path):
    y = (lambda r: r["pol"]) if which == "pol" else (lambda r: np.where(r["s11"] > 0, r["s11"], np.nan))
    fig, axes = plt.subplots(3, 2, figsize=(11, 11), sharex=True, sharey=True)
    axes = axes.ravel()
    for ax, (title, sym, key, cases) in zip(axes, PANELS):
        for case, color in zip(cases, ramp_colors(len(cases))):
            r = runs[case]
            ax.plot(r["theta"], y(r), color=color, lw=2,
                    label=f"{sym} = {r['shape'][key]:g}   (Γ {r['gamma']:.0f}°, ρ {r['rho']:.0f}%)"
                          + ("  screening" if case == "baseline" else ""))
        ax.set_title(f"Changing {title}", loc="left", fontsize=10, color=INK)
        ax.legend(fontsize=8, loc=LEGEND_LOC[which])
    # seeds: same statistics, different realization
    ax = axes[4]
    for i, case in enumerate(["seed_2", "seed_3", "seed_4"]):
        r = runs[case]
        ax.plot(r["theta"], y(r), color=GREY, lw=1.5,
                label=f"seeds 2–4 (ρ {', '.join(f'{runs[c]['rho']:.0f}' for c in ['seed_2', 'seed_3', 'seed_4'])}%)"
                if i == 0 else None)
    r = runs["baseline"]
    ax.plot(r["theta"], y(r), color=BLUE, lw=2, label=f"seed 1 (ρ {r['rho']:.0f}%)  screening")
    ax.set_title("Changing only the seed (same Γ, σ, ν, degrees)", loc="left", fontsize=10, color=INK)
    ax.legend(fontsize=8, loc=LEGEND_LOC[which])
    # paper best fit vs screening particle
    ax = axes[5]
    for case, color, name in [("baseline", BLUE, "screening particle"),
                              ("paper_bestfit", ORANGE, "≈ Ito et al. 2022 best fit")]:
        r = runs[case]
        ax.plot(r["theta"], y(r), color=color, lw=2,
                label=f"{name}   (Γ {r['gamma']:.0f}°, ρ {r['rho']:.0f}%)")
    ax.set_title("Screening particle vs the paper's best-fit particle", loc="left",
                 fontsize=10, color=INK)
    ax.legend(fontsize=8, loc=LEGEND_LOC[which])

    for ax in axes:
        ax.set_xlim(0, 180)
        ax.set_xticks(range(0, 181, 30))
        if which == "pol":
            ax.axhline(0, color=MUTED, lw=0.6)
            ax.set_ylim(-0.08, 0.9)   # headroom so the legend clears the curves
        else:
            ax.set_yscale("log")
    for ax in axes[4:]:
        ax.set_xlabel("Scattering angle (deg)")
    for ax in axes[::2]:
        ax.set_ylabel("−S12/S11" if which == "pol" else "S11")
    b = runs["baseline"]
    what = "Polarization −S12/S11" if which == "pol" else "Intensity S11 (log scale)"
    fig.suptitle(f"{what}: one shape parameter changed at a time\n"
                 f"{MATERIAL} (n = 1.675, k = 0.0212), solid, x = 20, "
                 f"{int(b['nrays']):,} rays, {180 / int(b['nbins']):g}° bins",
                 x=0.01, ha="left", color=INK)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(path, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"wrote {path.relative_to(REPO)}")


def main():
    runs = {c: load(c) for c in CASES}
    IMG_DIR.mkdir(parents=True, exist_ok=True)
    plot(runs, "pol", IMG_DIR / "param_effects_pol.png")
    plot(runs, "s11", IMG_DIR / "param_effects_s11.png")

    base = runs["baseline"]
    rows = []
    for c, r in runs.items():
        m = (r["theta"] > 0) & (r["theta"] < 180)
        i = np.nanargmax(np.where(m, r["pol"], np.nan))
        rows.append({"case": c, **{k: r["shape"][k] for k in ("sigma", "power_law", "lmin", "lmax", "seed")},
                     "gamma_deg": f"{r['gamma']:.1f}", "rho_pct": f"{r['rho']:.0f}",
                     "max_pol": f"{r['pol'][i]:.3f}", "angle_max_pol": f"{r['theta'][i]:g}",
                     "rms_diff_vs_screening_10_170": f"{rms_diff(r, base):.3f}"})
    path = OUT / "summary.csv"
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {path.relative_to(REPO)}")
    for r in rows:
        print(f"{r['case']:15s} Γ {r['gamma_deg']:>5s}  ρ {r['rho_pct']:>4s}%  "
              f"max {r['max_pol']} @ {r['angle_max_pol']:>4s}  rms vs screening {r['rms_diff_vs_screening_10_170']}")


if __name__ == "__main__":
    main()
