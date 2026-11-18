"""
Plot the materials-screening results for the docs.

Reads <results>/screening_results.csv and each run's outputS.out, and writes
to docs/img/:
  - screening_pol_overlay.png   -S12/S11 vs scattering angle, all materials
  - screening_s11_overlay.png   S11 vs scattering angle (log scale), all materials
  - screening_pol_panels.png    one small panel per material (others in grey),
                                so individual curves can be told apart
  - example_output.png          S11 and -S12/S11 for one material (README section 5)
  - shape_effect_panels.png     irregular particle vs Danielle's near-sphere, per
                                material (needs screening/sphere_reference/), plus
                                <results>/shape_effect.csv

Lines are coloured by log10(k): light blue = transparent, dark blue = strongly
absorbing. The legend lists materials in order of k.

Usage:
    python3 docs/plot_results.py                       # screening/ results
    python3 docs/plot_results.py --results screening/final_900k_1deg
    python3 docs/plot_results.py --example "Olivine"   # material for example_output.png
"""

import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, LogNorm

REPO = Path(__file__).resolve().parent.parent
DEFAULT_RESULTS = REPO / "screening"
IMG_DIR = REPO / "docs" / "img"

# Single-hue ordinal blue ramp (light -> dark), validated for a white surface
RAMP = ["#86b6ef", "#5598e7", "#2a78d6", "#1c5cab", "#0d366b"]
CMAP = LinearSegmentedColormap.from_list("k_ramp", RAMP)
GREY = "#c8c7c2"
INK = "#2b2b29"
MUTED = "#6b6a66"

plt.rcParams.update({
    "font.size": 10,
    "axes.edgecolor": MUTED, "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": "#e6e5e1", "grid.linewidth": 0.6,
    "legend.frameon": False,
})


def load(results_dir):
    rows = []
    with open(results_dir / "screening_results.csv", newline="") as f:
        for r in csv.DictReader(f):
            if r["status"] == "failed":
                print(f"skipping {r['material']} (failed: {r['error']})")
                continue
            run_dir = Path(r["run_dir"])
            run_dir = run_dir if run_dir.is_absolute() else REPO / run_dir
            d = np.loadtxt(run_dir / "outputS.out")
            r["theta"], r["s11"] = d[:, 0], d[:, 1]
            with np.errstate(divide="ignore", invalid="ignore"):
                r["pol"] = -d[:, 2] / d[:, 1]
            r["k"] = float(r["k"])
            rows.append(r)
    rows.sort(key=lambda r: r["k"])
    return rows


def k_norm(rows):
    ks = [r["k"] for r in rows]
    return LogNorm(vmin=min(ks), vmax=max(ks))


def angle_axis(ax):
    ax.set_xlim(0, 180)
    ax.set_xticks(range(0, 181, 30))
    ax.set_xlabel("Scattering angle (deg)")


def colorbar(fig, ax, norm):
    sm = plt.cm.ScalarMappable(norm=norm, cmap=CMAP)
    cb = fig.colorbar(sm, ax=ax, pad=0.02, fraction=0.035)
    cb.set_label("absorption index k (log scale)", color=INK)
    cb.outline.set_visible(False)


def subtitle(rows):
    r = rows[0]
    return f"solid particle, x = 20, {int(float(r['nrays'])):,} rays, {180 / int(r['nbins']):g}° bins"


def plot_overlay(rows, which, path):
    norm = k_norm(rows)
    fig, ax = plt.subplots(figsize=(10, 5.2))
    for r in rows:
        y = r["pol"] if which == "pol" else np.where(r["s11"] > 0, r["s11"], np.nan)
        ax.plot(r["theta"], y, color=CMAP(norm(r["k"])), lw=2,
                marker="o", ms=3, label=f"{r['material']}  (k = {r['k']:.3g})")
    angle_axis(ax)
    if which == "pol":
        ax.axhline(0, color=MUTED, lw=0.8)
        ax.set_ylabel("Degree of linear polarization  −S12/S11")
        ax.set_title("Polarization vs scattering angle, all screened materials\n" + subtitle(rows),
                     color=INK, loc="left")
    else:
        ax.set_yscale("log")
        ax.set_ylabel("Phase function S11 (normalized)")
        ax.set_title("Intensity vs scattering angle, all screened materials\n" + subtitle(rows),
                     color=INK, loc="left")
    ax.legend(loc="upper left", bbox_to_anchor=(1.16, 1.0), fontsize=8.5,
              title="ordered by k", title_fontsize=8.5)
    colorbar(fig, ax, norm)
    fig.savefig(path, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"wrote {path.relative_to(REPO)}")


def plot_panels(rows, path):
    norm = k_norm(rows)
    ncol = 4
    nrow = int(np.ceil(len(rows) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.2 * ncol, 2.5 * nrow),
                             sharex=True, sharey=True)
    axes = np.atleast_1d(axes).ravel()
    for ax, r in zip(axes, rows):
        for other in rows:
            if other is not r:
                ax.plot(other["theta"], other["pol"], color=GREY, lw=1)
        ax.plot(r["theta"], r["pol"], color=CMAP(norm(r["k"])), lw=2)
        ax.axhline(0, color=MUTED, lw=0.6)
        ax.set_title(f"{r['material']}\nn = {r['n']}, k = {r['k']:.3g}", fontsize=8.5,
                     color=INK)
        ax.set_xlim(0, 180)
        ax.set_xticks(range(0, 181, 60))
    for ax in axes[len(rows):]:
        ax.set_visible(False)
    for ax in axes[(nrow - 1) * ncol:]:
        ax.set_xlabel("angle (deg)")
    for ax in axes[::ncol]:
        ax.set_ylabel("−S12/S11")
    fig.suptitle("Polarization per material (grey = all other materials)  —  " + subtitle(rows),
                 color=INK, x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(path, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"wrote {path.relative_to(REPO)}")


def plot_example(rows, name, path):
    match = [r for r in rows if r["material"].lower() == name.lower()]
    r = match[0] if match else rows[len(rows) // 2]
    color = RAMP[3]
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(7, 6.5), sharex=True)
    a1.plot(r["theta"], np.where(r["s11"] > 0, r["s11"], np.nan), color=color, lw=2,
            marker="o", ms=3)
    a1.set_yscale("log")
    a1.set_ylabel("S11 (intensity)")
    a1.set_title(f"Example output: {r['material']} (n = {r['n']}, k = {r['k']:.3g})\n"
                 + subtitle(rows), color=INK, loc="left")
    a2.plot(r["theta"], r["pol"], color=color, lw=2, marker="o", ms=3)
    a2.axhline(0, color=MUTED, lw=0.8)
    a2.set_ylabel("−S12/S11 (polarization)")
    angle_axis(a2)
    fig.tight_layout()
    fig.savefig(path, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"wrote {path.relative_to(REPO)}")


def plot_shape_effect(rows, ref_rows, path, csv_path):
    """Irregular particle vs near-sphere reference, one panel per material.

    Also writes csv_path with the rms difference of -S12/S11 over 10-170 deg.
    """
    ref = {r["material"]: r for r in ref_rows}
    pairs = [(r, ref[r["material"]]) for r in rows if r["material"] in ref]
    blue, orange = "#2a78d6", "#eb6834"   # categorical slots 1 and 2
    ncol = 4
    nrow = int(np.ceil(len(pairs) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.2 * ncol, 2.5 * nrow),
                             sharex=True, sharey=True)
    axes = np.atleast_1d(axes).ravel()
    table = []
    for ax, (r, s) in zip(axes, pairs):
        ax.plot(s["theta"], s["pol"], color=orange, lw=2, label="near-sphere (Danielle's shape)")
        ax.plot(r["theta"], r["pol"], color=blue, lw=2, label="irregular (screening shape)")
        ax.axhline(0, color=MUTED, lw=0.6)
        m = (r["theta"] >= 10) & (r["theta"] <= 170)
        rms = float(np.sqrt(np.nanmean((r["pol"][m] - s["pol"][m]) ** 2)))
        table.append({"material": r["material"], "n": r["n"], "k": r["k"],
                      "rms_diff_pol_10_170": f"{rms:.4f}",
                      "max_pol_sphere": s["max_pol"], "angle_max_pol_sphere": s["angle_max_pol"],
                      "max_pol_irregular": r["max_pol"],
                      "angle_max_pol_irregular": r["angle_max_pol"]})
        ax.set_title(f"{r['material']}  (k = {r['k']:.3g})\nrms difference {rms:.3f}",
                     fontsize=8.5, color=INK)
        ax.set_xlim(0, 180)
        ax.set_xticks(range(0, 181, 60))
    for ax in axes[len(pairs):]:
        ax.set_visible(False)
    for ax in axes[(nrow - 1) * ncol:]:
        ax.set_xlabel("angle (deg)")
    for ax in axes[::ncol]:
        ax.set_ylabel("−S12/S11")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.suptitle("Shape effect on polarization: same material, two shapes  —  " + subtitle(rows),
                 color=INK, x=0.01, ha="left", y=0.995)
    fig.legend(handles, labels, loc="upper left", ncol=2, fontsize=9,
               bbox_to_anchor=(0.01, 0.965))
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(path, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"wrote {path.relative_to(REPO)}")
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(table[0]))
        w.writeheader()
        w.writerows(table)
    print(f"wrote {csv_path.relative_to(REPO)}")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", type=Path, default=DEFAULT_RESULTS,
                    help="folder holding screening_results.csv (default: screening/)")
    ap.add_argument("--reference", type=Path, default=REPO / "screening" / "sphere_reference",
                    help="near-sphere reference screen for the shape-effect figure "
                         "(skipped if missing)")
    ap.add_argument("--img", type=Path, default=IMG_DIR, help="where to write PNGs")
    ap.add_argument("--example", default="Iron-rich olivine (fayalite)",
                    help="material shown in example_output.png")
    args = ap.parse_args()

    rows = load(args.results.resolve())
    if not rows:
        raise SystemExit("no successful runs to plot")
    img = args.img.resolve()
    img.mkdir(parents=True, exist_ok=True)
    plot_overlay(rows, "pol", img / "screening_pol_overlay.png")
    plot_overlay(rows, "s11", img / "screening_s11_overlay.png")
    plot_panels(rows, img / "screening_pol_panels.png")
    plot_example(rows, args.example, img / "example_output.png")
    ref_dir = args.reference.resolve()
    if (ref_dir / "screening_results.csv").exists():
        plot_shape_effect(rows, load(ref_dir), img / "shape_effect_panels.png",
                          args.results.resolve() / "shape_effect.csv")
    else:
        print(f"no reference screen at {ref_dir}; skipping shape-effect figure")


if __name__ == "__main__":
    main()
