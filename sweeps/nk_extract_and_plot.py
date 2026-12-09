"""
Extract and plot the refractive-index (n x k) sweep from sweeps/run_nk_sweep.py.

Reads sweeps/nk/n*_k*/outputS.out (+ params.json, details.out) and writes:
  sweeps/nk/nk_results.csv            one row per run (see COLUMNS below)
  sweeps/nk/nk_materials_compare.csv  the 12 screened materials vs the grid
  sweeps/nk/plots/fig1_pol_vs_angle.png    -S12/S11 vs angle, one panel per k, one curve per n
  sweeps/nk/plots/fig2_s11_vs_angle.png    S11 vs angle (log), same layout
  sweeps/nk/plots/fig3_pmax_vs_n.png       P_max and its angle vs n, one line per k
  sweeps/nk/plots/fig4_negative_branch.png inversion angle and P_min vs n, one line per k
  sweeps/nk/plots/screening_particle.png   copy of the docs render of the particle

Definitions (same as the materials screen, screening/run_screening.py):
  pol = -S12/S11. The 0 and 180 deg rows are half-width bins, so extremes are
  searched strictly inside (0, 180).
  P_max, angle_P_max: maximum of pol.
  P_min, angle_P_min: minimum of pol at angles >= 90 deg (negative branch).
  inversion_angle: going from angle_P_max towards 180 deg, the first bin where
    pol < 0, linearly interpolated with the bin before it. Blank if pol never
    goes negative there. With 20k rays / 5 deg bins the per-bin pol noise is
    ~0.015, and the minimum of ~18 noisy bins is ~-1.8 sigma from noise alone, so a
    branch would count as significant only below -2 sigma.
  neg_branch_significant: set to "no" for every run (BACKSCATTER_OVERRULED).
    n = 1.3 and 1.4 at k = 0 pass the -2 sigma test, but near-twin runs from the
    screen (same mesh, same ray seed) disagree: water ice (n 1.308) has -0.025
    at 165 deg vs -0.064 at 175 deg here, CO2 ice (n 1.41) has -0.000 vs -0.035
    at 170 deg. These are single-bin noise spikes; neg_branch_note says so.
    The inversion angles therefore are within noise too. The numbers are kept.
  P_min_fwd, angle_P_min_fwd: minimum of pol at angles below angle_P_max
    (the forward-side negative branch seen for the ices in the screen).
  pol_noise_est: per-bin pol noise estimated from this run's own roughness.
  S11_180: last row of outputS.out (sirismp normalizes 1/2 * int S11 sin(theta) = 1),
    the same value the screen stored as S11_180.

Usage:
    python3 sweeps/nk_extract_and_plot.py
"""

import csv
import json
import shutil
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

REPO = Path(__file__).resolve().parent.parent
NK_DIR = REPO / "sweeps" / "nk"
PLOT_DIR = NK_DIR / "plots"
SCREEN_CSV = REPO / "screening" / "screening_results.csv"
PARTICLE_IMG = REPO / "docs" / "img" / "screening_particle_sigma0.2_nu4_l2-10_seed1.png"

NEG_BRANCH_MIN_ANGLE = 90.0
# Per-bin -S12/S11 noise at 20k rays, 5 deg bins: 100k rays @ 5 deg = 0.0069
# (sweeps/rays/results.md) scaled by sqrt(100k/20k)
POL_NOISE = 0.0069 * np.sqrt(5)
# A minimum over ~10-20 noisy bins is about -1.8 sigma from noise alone, so a
# negative branch counts as significant only below -2 sigma.
NEG_SIGNIFICANT = -2 * POL_NOISE
# The backscatter-side branch is overruled as noise for every run (see the
# docstring): the screen's near-twin runs do not reproduce the -2 sigma dips.
BACKSCATTER_OVERRULED = True
OVERRULE_NOTE = ("passes the -2 sigma test but overruled as a single-bin noise spike: "
                 "screen near-twins (same mesh and ray seed) disagree - water ice n 1.308 "
                 "gives -0.025 at 165 deg (grid n 1.3: -0.064 at 175 deg), CO2 ice n 1.41 "
                 "gives -0.000 (grid n 1.4: -0.035 at 170 deg)")
S11_REL_NOISE = 0.035 * np.sqrt(5)
BOLD_N = (1.3, 1.6, 1.9)   # the 0.3-step reading of the grid

# Style: same as docs/plot_results.py
RAMP = ["#86b6ef", "#5598e7", "#2a78d6", "#1c5cab", "#0d366b"]
CMAP = LinearSegmentedColormap.from_list("n_ramp", RAMP)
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

COLUMNS = ["n", "k", "k_sirismp", "P_max", "angle_P_max", "P_min", "angle_P_min",
           "inversion_angle", "neg_branch_significant", "neg_branch_note",
           "P_min_fwd", "angle_P_min_fwd",
           "S11_180", "S11_0", "Q_abs", "Q_sca", "pol_noise_est", "runtime_s", "run"]


# ============================================================
# EXTRACT
# ============================================================

def read_details(path):
    out = {}
    for line in Path(path).read_text().splitlines():
        key, _, val = line.partition(":")
        if key.strip() in ("Q_abs", "Q_sca"):
            out[key.strip()] = float(val)
    return out


def summarize(theta, s11, s12):
    pol = -s12 / s11
    inside = (theta > 0) & (theta < 180)
    idx = np.flatnonzero(inside)
    i_max = idx[np.argmax(pol[idx])]
    back = np.flatnonzero(inside & (theta >= NEG_BRANCH_MIN_ANGLE))
    i_min = back[np.argmin(pol[back])]

    fwd = np.flatnonzero(inside & (theta < theta[i_max]))
    i_fwd = fwd[np.argmin(pol[fwd])] if len(fwd) else i_max

    inversion = np.nan
    for i in range(i_max + 1, idx[-1] + 1):
        if pol[i] < 0:
            t0, t1, p0, p1 = theta[i - 1], theta[i], pol[i - 1], pol[i]
            inversion = t0 + (t1 - t0) * p0 / (p0 - p1)
            break

    # Rough per-bin noise estimate from this run alone: rms residual from a
    # 3-bin running mean, scaled by sqrt(3/2) (exact for white noise on a
    # straight line). Inflated where the curve has real sharp features.
    q = pol[1:-1]
    resid = q[1:-1] - (q[:-2] + q[1:-1] + q[2:]) / 3
    noise_est = np.sqrt(1.5) * np.sqrt(np.mean(resid ** 2))
    passes_2sigma = bool(pol[i_min] < NEG_SIGNIFICANT)
    if pol[i_min] >= 0:
        note = "no negative values"
    elif passes_2sigma and BACKSCATTER_OVERRULED:
        note = OVERRULE_NOTE
    else:
        note = "within noise (not below -2 sigma)"
    return {
        "P_max": pol[i_max], "angle_P_max": theta[i_max],
        "P_min": pol[i_min], "angle_P_min": theta[i_min],
        "inversion_angle": inversion,
        "neg_branch_significant": passes_2sigma and not BACKSCATTER_OVERRULED,
        "neg_branch_note": note,
        "P_min_fwd": pol[i_fwd], "angle_P_min_fwd": theta[i_fwd],
        "pol_noise_est": noise_est,
        "S11_0": s11[0], "S11_180": s11[-1],
    }


def load_runs():
    runs = []
    for run_dir in sorted(NK_DIR.glob("n*_k*")):
        pj = run_dir / "params.json"
        if not pj.exists():
            print(f"skipping {run_dir.name}: no params.json (not finished)")
            continue
        p = json.loads(pj.read_text())
        d = np.loadtxt(run_dir / "outputS.out")
        theta, s11, s12 = d[:, 0], d[:, 1], d[:, 2]
        r = {"n": p["n"], "k": p["k"], "k_sirismp": p["k_sirismp"],
             "runtime_s": p["runtime_s"], "run": run_dir.name,
             "theta": theta, "s11": s11, "pol": -s12 / s11}
        r.update(summarize(theta, s11, s12))
        r.update(read_details(run_dir / "details.out"))
        runs.append(r)
    runs.sort(key=lambda r: (r["k"], r["n"]))
    return runs


def fmt(v):
    if isinstance(v, (bool, np.bool_)):
        return "yes" if v else "no"
    if isinstance(v, (float, np.floating)):
        return "" if np.isnan(v) else f"{v:.6g}"
    return v


def write_results(runs):
    path = NK_DIR / "nk_results.csv"
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLUMNS, extrasaction="ignore")
        w.writeheader()
        for r in runs:
            w.writerow({c: fmt(r[c]) for c in COLUMNS})
    print(f"wrote {path.relative_to(REPO)}")


def compare_materials(runs):
    """Each screened material vs the three grid lines (k = 0, 0.05, 0.5), each
    linearly interpolated in n at the material's n. grid_k is the nearest grid
    k in log k (k = 0 stands for k < 0.05/7). in_grid = n inside 1.3-1.9 and
    k <= 1 (pyrrhotite, k = 1.86, is outside the grid in k)."""
    ks = sorted({r["k"] for r in runs})
    rows = []
    with open(SCREEN_CSV, newline="") as f:
        screen = [r for r in csv.DictReader(f) if r["status"] != "failed"]
    for m in screen:
        n, k = float(m["n"]), float(m["k"])
        k_near = min(ks, key=lambda g: abs(np.log10(max(g, 0.05 / 7)) - np.log10(max(k, 1e-12))))
        row = {"material": m["material"], "n": n, "k": k, "grid_k": k_near,
               "P_max": float(m["max_pol"]), "angle_P_max": float(m["angle_max_pol"])}
        lo, hi = min(r["n"] for r in runs), max(r["n"] for r in runs)
        row["in_grid"] = bool(lo <= n <= hi and k <= 1.0)
        for g in ks:
            line = sorted((r for r in runs if r["k"] == g), key=lambda r: r["n"])
            ns = [r["n"] for r in line]
            ok = lo <= n <= hi
            row[f"grid_P_max_k{g:g}"] = np.interp(n, ns, [r["P_max"] for r in line]) if ok else np.nan
            if g == k_near:
                row["grid_angle_P_max_nearest_k"] = (
                    np.interp(n, ns, [r["angle_P_max"] for r in line]) if ok else np.nan)
        rows.append(row)
    path = NK_DIR / "nk_materials_compare.csv"
    cols = list(rows[0])
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in rows:
            w.writerow({c: fmt(r[c]) for c in cols})
    print(f"wrote {path.relative_to(REPO)}")
    return rows


# ============================================================
# PLOTS
# ============================================================

def n_color(n, ns):
    return CMAP((n - min(ns)) / (max(ns) - min(ns)))


def k_colors(ks):
    return {k: CMAP(i / max(len(ks) - 1, 1)) for i, k in enumerate(ks)}


def k_label(k):
    return f"k = {k:g}"


def settings_text(runs):
    r0 = runs[0]
    k0 = r0["k_sirismp"] if r0["k"] == 0 else None
    note = "" if (k0 is None or k0 == 0) else f"\n(k = 0 run as k = {k0:g})"
    return ("Screening particle: Gaussian sphere\nσ 0.2, ν 4, degrees 2–10, seed 1\n"
            "size parameter x = 20, solid\n20,000 rays, 5° bins" + note)


def particle_panel(ax, runs):
    ax.axis("off")
    if PARTICLE_IMG.exists():
        ax.imshow(plt.imread(PARTICLE_IMG))
    ax.text(0.5, -0.02, settings_text(runs), transform=ax.transAxes,
            ha="center", va="top", fontsize=8.5, color=MUTED)


def curves_figure(runs, key, ylabel, path, log=False, title=""):
    ks = sorted({r["k"] for r in runs})
    ns = sorted({r["n"] for r in runs})
    fig = plt.figure(figsize=(14, 4.6))
    gs = fig.add_gridspec(1, len(ks) + 1, width_ratios=[1] * len(ks) + [0.62], wspace=0.08)
    axes = [fig.add_subplot(gs[0, 0])]
    axes += [fig.add_subplot(gs[0, i], sharey=axes[0]) for i in range(1, len(ks))]
    for ax, k in zip(axes, ks):
        for r in sorted((r for r in runs if r["k"] == k), key=lambda r: r["n"]):
            bold = round(r["n"], 2) in BOLD_N
            inside = slice(None) if key == "s11" else slice(1, -1)
            y = r[key][inside].copy()
            if log:
                y[y <= 0] = np.nan   # S11 = 0 in the 0 deg half-bin of absorbing runs
            ax.plot(r["theta"][inside], y, color=n_color(r["n"], ns),
                    lw=2.4 if bold else 1.0, alpha=1 if bold else 0.85,
                    label=f"n = {r['n']:.1f}", zorder=3 if bold else 2)
        ax.set_title(k_label(k), color=INK, fontsize=11)
        ax.set_xlim(0, 180)
        ax.set_xticks(range(0, 181, 30))
        ax.set_xlabel("scattering angle (deg)")
        if key == "pol":
            ax.axhline(0, color=MUTED, lw=0.8, zorder=1)
        if log:
            ax.set_yscale("log")
    for ax in axes[1:]:
        ax.tick_params(labelleft=False)
    axes[0].set_ylabel(ylabel)
    handles, labels = axes[0].get_legend_handles_labels()
    axes[-1].legend(handles, labels, loc="upper right" if key == "s11" else "upper right",
                    fontsize=8.5, title="bold: n = 1.3, 1.6, 1.9", title_fontsize=8)
    particle_panel(fig.add_subplot(gs[0, -1]), runs)
    if title:
        fig.suptitle(title, x=0.06, ha="left", color=INK, fontsize=12)
    fig.savefig(path, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"wrote {path.relative_to(REPO)}")


def lines_vs_n(ax, runs, key, ks, colors, err=None, hollow=None):
    """One line per k vs n. err: half-width of a shaded band. hollow(r) -> True
    draws that point as an open marker (e.g. not significant above noise)."""
    ends = []
    for k in ks:
        line = sorted((r for r in runs if r["k"] == k), key=lambda r: r["n"])
        line = [r for r in line if np.isfinite(r[key])]
        if not line:
            continue
        x = np.array([r["n"] for r in line])
        y = np.array([r[key] for r in line], dtype=float)
        ax.plot(x, y, "-", color=colors[k], lw=2, label=k_label(k), zorder=3)
        filled = np.array([not (hollow and hollow(r)) for r in line])
        ax.plot(x[filled], y[filled], "o", color=colors[k], ms=5, zorder=4)
        ax.plot(x[~filled], y[~filled], "o", mfc="white", mec=colors[k], mew=1.4, ms=5, zorder=4)
        if err is not None:
            ax.fill_between(x, y - err, y + err, color=colors[k], alpha=0.15, lw=0)
        ends.append([y[-1], x[-1], k_label(k)])
    # direct labels at the right end, nudged apart so they never overlap
    ends.sort()
    ymin, ymax = ax.get_ylim()
    gap = 0.06 * (ymax - ymin)
    for i in range(1, len(ends)):
        ends[i][0] = max(ends[i][0], ends[i - 1][0] + gap)
    for y_lab, x_end, text in ends:
        ax.annotate(text, (x_end, y_lab), xytext=(8, 0), textcoords="offset points",
                    va="center", fontsize=8.5, color=INK, annotation_clip=False)
    ax.set_xticks([1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9])
    ax.set_xlim(1.27, 2.0)
    ax.set_xlabel("real part n")
    for n in BOLD_N:
        ax.axvline(n, color="#e6e5e1", lw=2.5, zorder=0)


def fig3(runs, materials, path):
    ks = sorted({r["k"] for r in runs})
    colors = k_colors(ks)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.3))
    lines_vs_n(a1, runs, "P_max", ks, colors, err=POL_NOISE)
    a1.set_ylabel("P_max = max(−S12/S11)")
    lines_vs_n(a2, runs, "angle_P_max", ks, colors, err=2.5)
    a2.set_ylabel("angle of P_max (deg)")
    # screened materials inside the n range, coloured by the nearest grid k
    for m in materials:
        if not m["in_grid"]:
            continue
        for ax, key in ((a1, "P_max"), (a2, "angle_P_max")):
            ax.plot(m["n"], m[key], "D", mfc="white", mec=colors[m["grid_k"]], mew=1.6,
                    ms=6, zorder=4)
    a1.plot([], [], "D", mfc="white", mec=MUTED, mew=1.6, ms=6,
            label="screened material\n(edge = nearest k)")
    a1.legend(loc="best", fontsize=8.5)
    fig.suptitle("Polarization maximum vs real part n   (shaded: ±1σ noise at 20k rays / 5° bins; "
                 "angle band = ±½ bin; grey verticals: n = 1.3, 1.6, 1.9)",
                 x=0.06, ha="left", color=INK, fontsize=12)
    fig.tight_layout()
    fig.savefig(path, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"wrote {path.relative_to(REPO)}")


def fig4(runs, path):
    ks = sorted({r["k"] for r in runs})
    colors = k_colors(ks)
    fig, (a1, a2, a3) = plt.subplots(1, 3, figsize=(15, 4.3))
    not_sig = lambda key: (lambda r: r[key] > NEG_SIGNIFICANT)   # noqa: E731
    back_not_sig = lambda r: not r["neg_branch_significant"]      # noqa: E731
    for ax in (a1, a3):
        ax.axhspan(-POL_NOISE, POL_NOISE, color="#ecebe7", lw=0, zorder=0)
        ax.axhline(0, color=MUTED, lw=0.8, zorder=1)
        ax.set_ylim(-0.08, 0.17)
    lines_vs_n(a1, runs, "P_min", ks, colors, hollow=back_not_sig)
    a1.set_ylabel("min(−S12/S11) at angles ≥ 90°")
    a1.set_title("backscatter side (all within noise)", color=INK, fontsize=10.5)
    if BACKSCATTER_OVERRULED:
        a1.text(0.97, 0.03, "n = 1.3 / 1.4 dips are single-bin spikes: water ice (n 1.308)\n"
                "gives −0.025, CO₂ ice (n 1.41) −0.000 on the same particle",
                transform=a1.transAxes, fontsize=7.5, color=MUTED, ha="right", va="bottom")
    lines_vs_n(a2, runs, "inversion_angle", ks, colors, hollow=back_not_sig)
    a2.set_ylabel("inversion angle (deg)")
    a2.set_title("backscatter inversion angle (k = 0; within noise)", color=INK, fontsize=10.5)
    missing = [r for r in runs if np.isnan(r["inversion_angle"])]
    if missing:
        a2.text(0.5, 0.03, f"{len(missing)} of {len(runs)} runs never go negative "
                "after P_max (no point)", transform=a2.transAxes, fontsize=8, color=MUTED,
                ha="center", va="bottom")
    k0 = [r for r in runs if r["k"] == 0]   # for k > 0 the "minimum" is just the 5 deg bin (positive)
    lines_vs_n(a3, k0, "P_min_fwd", [0.0], colors, hollow=not_sig("P_min_fwd"))
    a3.set_ylim(-0.08, 0.05)
    a3.set_ylabel("min(−S12/S11) at angles < angle of P_max")
    a3.set_title("forward side, before P_max (k = 0 only)", color=INK, fontsize=10.5)
    a1.legend(loc="upper left", fontsize=8.5)
    fig.suptitle("Negative polarization vs n   (grey band: ±1σ noise at 20k rays / 5° bins; "
                 "open markers: within noise)",
                 x=0.06, ha="left", color=INK, fontsize=12)
    fig.tight_layout()
    fig.savefig(path, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"wrote {path.relative_to(REPO)}")


def main():
    # S11 is exactly 0 in the 0 deg half-bin for absorbing runs (as in the screen),
    # so -S12/S11 is NaN there; extremes are searched inside (0, 180) anyway.
    np.seterr(divide="ignore", invalid="ignore")
    runs = load_runs()
    if not runs:
        raise SystemExit("no finished runs in sweeps/nk/")
    PLOT_DIR.mkdir(parents=True, exist_ok=True)
    write_results(runs)
    materials = compare_materials(runs)
    if PARTICLE_IMG.exists():
        shutil.copy(PARTICLE_IMG, PLOT_DIR / "screening_particle.png")
    curves_figure(runs, "pol", "−S12/S11", PLOT_DIR / "fig1_pol_vs_angle.png",
                  title="Degree of linear polarization vs scattering angle, by refractive index")
    curves_figure(runs, "s11", "S11 (normalized)", PLOT_DIR / "fig2_s11_vs_angle.png", log=True,
                  title="Phase function S11 vs scattering angle, by refractive index")
    fig3(runs, materials, PLOT_DIR / "fig3_pmax_vs_n.png")
    fig4(runs, PLOT_DIR / "fig4_negative_branch.png")

    print(f"\n{'run':14s} {'Pmax':>6s} {'@':>4s} {'Pmin':>7s} {'@':>4s} {'inv':>6s} {'S11_180':>8s}")
    for r in runs:
        inv = "" if np.isnan(r["inversion_angle"]) else f"{r['inversion_angle']:.1f}"
        print(f"{r['run']:14s} {r['P_max']:6.3f} {r['angle_P_max']:4.0f} {r['P_min']:7.3f} "
              f"{r['angle_P_min']:4.0f} {inv:>6s} {r['S11_180']:8.4f}")


if __name__ == "__main__":
    main()
