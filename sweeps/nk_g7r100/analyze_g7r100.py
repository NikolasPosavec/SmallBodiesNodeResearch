"""
Analysis and figures for the n x k sweep on the Γ 7°, ρ 100% particle.

Reads
  runs/rays20k/<run>/       21 grid runs at 20,000 rays (run_g7r100.py)
  runs/rays200k/<run>/      the 7 k = 0 runs at 200,000 rays
  sweeps/nk/<run>/          the Dec 3 runs on the screening particle (for comparison)
  sweeps/gamma_rho/runs/x20/G07_R100__*/   Dec 8 named materials on this same
                            particle, same settings (20k rays, ray seed 12345)

P_max, two ways (step 5 of the brief)
  raw:      the single highest 5° bin strictly inside (0°, 180°), as on Dec 3.
  smoothed: the highest value of the 3-bin running mean of −S12/S11 over the
            35 interior bins (5°…175°); its angle is the centre bin. This is the
            value used in the figures. A 3-bin mean has 1/√3 of the per-bin noise,
            but it also flattens a real sharp peak (see fresnel_check.csv for the
            size of that bias on a smooth curve).
  The forward-side minimum is searched below the smoothed P_max angle.

Noise for this particle
  sigma_20k(k = 0): measured per n from the 20k and 200k runs. Both use ray seed
    12345, so the 200k run contains the 20k run's rays (sirismp's ray stream is a
    prefix). With X200 = 0.1·X20 + 0.9·Y: Var(X20 − X200) = 0.9·σ20², so
    σ20 = rms(X20 − X200) / √0.9 over the interior bins, σ200 = σ20 / √10.
  k > 0: the run's own estimate (rms residual from a 3-bin running mean × √1.5,
    as on Dec 3); it is inflated where the curve has real sharp features.

Noise is not the same at every angle. Bins near 0° and 180° cover little solid
  angle and collect few rays. From the 7 pairs of 20k/200k k = 0 runs the per-bin
  noise at 170-175° is 1.6-2x the average (noise_profile.csv). Model used:
  σ(θ) = σ_run · w(θ)^-p / rms(w^-p), w = S11·sin θ of the run (of the 200k twin
  for k = 0 at 20k), p = 0.25: a Gaussian-likelihood fit of p to the 245
  20k-200k differences gives p = 0.35-0.40, z-score balance between edge (θ ≤ 15°
  or ≥ 165°) and middle bins gives 0.20-0.25 (pure ray counting would be 0.5,
  which overstates the edge noise). σ_run is the uniform σ above.

Negative-polarization test (Dec 3's, plus a spike check, with σ(θ))
  A side (backscatter θ ≥ 90°, or forward θ < angle of P_max) counts as having a
  significant negative branch if some bin i on it has (1) pol_i < −2σ(θ_i) (Dec 3
  test, now with the local σ) and (2) the 3-bin mean centred on it below
  −2·rms(σ_i-1..i+1)/√3, i.e. it is not a single-bin spike. On Dec 3 two backscatter dips passed (1) and were later shown to be
  single-bin spikes by near-twin runs; (2) is that check made automatic. For k = 0
  the 200k runs (σ ≈ 3× smaller) are the decisive check.

Fresnel check (k = 0.5): single external reflection, incidence i = (180° − θ)/2,
  P = (Rs − Rp)/(Rs + Rp) with complex m = n + ik, at the 5° bin centres.

Writes (in sweeps/nk_g7r100/)
  results.csv             one row per run (both particles, all ray counts)
  pmax_raw_vs_smoothed.csv  k = 0: raw and smoothed P_max at 20k and 200k
  fresnel_check.csv       k = 0.5 vs Fresnel, both particles
  materials_compare.csv   Dec 8 named materials on this particle vs the grid
  plots/fig1_pol_vs_angle.png, fig2_s11_vs_angle.png, fig3_pmax_vs_n.png,
  plots/fig4_negative_branch.png, fig5_compare_particles.png, fig6_noise_k0.png,
  plots/fig7_k05_fresnel.png (needs diag_single_reflection.py run first)

Usage:
    python3 sweeps/nk_g7r100/analyze_g7r100.py
"""

import csv
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "sweeps"))
sys.path.insert(0, str(REPO / "docs"))
import nk_extract_and_plot as dec3  # noqa: E402  (Dec 3 style, colours, lines_vs_n)
from render_particles import draw, read_off  # noqa: E402

RUNS20 = HERE / "runs" / "rays20k"
RUNS200 = HERE / "runs" / "rays200k"
DEC3 = REPO / "sweeps" / "nk"
MATERIAL_RUNS = REPO / "sweeps" / "gamma_rho" / "runs" / "x20"
PARTICLE = json.loads((HERE / "particle.json").read_text())
MESH = REPO / PARTICLE["mesh"]
PLOTS = HERE / "plots"

INK, MUTED, BOLD_N = dec3.INK, dec3.MUTED, dec3.BOLD_N
DEC3_SIGMA20 = dec3.POL_NOISE        # 0.015: screening particle, 20k rays, 5° bins
PREFIX_FACTOR = np.sqrt(0.9)         # see docstring
SPIKE_FACTOR = 1 / np.sqrt(3)        # noise of a 3-bin mean relative to one bin
NOISE_EXPONENT = 0.25                # σ(θ) ∝ (S11 sin θ)^-p, see docstring

COLUMNS = ["particle", "nrays", "n", "k", "P_max_raw", "angle_raw", "P_max_s3", "angle_s3",
           "raw_minus_s3", "sigma_bin", "sigma_source",
           "P_min_back", "angle_P_min_back", "P_min_back_s3", "back_significant",
           "inversion_angle", "P_min_fwd", "angle_P_min_fwd", "P_min_fwd_s3",
           "fwd_significant", "sigma_175_over_mean", "pol_noise_self", "S11_0", "S11_180", "Q_abs", "Q_sca",
           "runtime_s", "run_dir"]


# ============================================================
# EXTRACT
# ============================================================

def running_mean3(pol):
    """3-bin running mean of the 35 interior bins -> values at rows 2..34 (10°..170°)."""
    inner = pol[1:-1]
    s = np.full_like(pol, np.nan)
    s[2:-2] = (inner[:-2] + inner[1:-1] + inner[2:]) / 3
    return s


def summarize(theta, s11, s12):
    pol = -s12 / s11
    sm = running_mean3(pol)
    inside = np.arange(1, len(theta) - 1)
    i_raw = inside[np.nanargmax(pol[inside])]
    i_s = int(np.nanargmax(sm))
    back = inside[theta[inside] >= dec3.NEG_BRANCH_MIN_ANGLE]
    i_back = back[np.nanargmin(pol[back])]
    fwd = inside[theta[inside] < theta[i_s]]
    i_fwd = fwd[np.nanargmin(pol[fwd])] if len(fwd) else i_s

    inversion = np.nan
    for i in range(i_raw + 1, inside[-1] + 1):
        if pol[i] < 0:
            t0, t1, p0, p1 = theta[i - 1], theta[i], pol[i - 1], pol[i]
            inversion = t0 + (t1 - t0) * p0 / (p0 - p1)
            break

    q = pol[1:-1]
    resid = q[1:-1] - (q[:-2] + q[1:-1] + q[2:]) / 3
    return {
        "pol": pol, "pol_s3": sm,
        "P_max_raw": pol[i_raw], "angle_raw": theta[i_raw],
        "P_max_s3": sm[i_s], "angle_s3": theta[i_s],
        "raw_minus_s3": pol[i_raw] - sm[i_s],
        "P_min_back": pol[i_back], "angle_P_min_back": theta[i_back],
        "P_min_back_s3": sm[i_back], "i_back": i_back,
        "inversion_angle": inversion,
        "P_min_fwd": pol[i_fwd], "angle_P_min_fwd": theta[i_fwd],
        "P_min_fwd_s3": sm[i_fwd], "i_fwd": i_fwd,
        "pol_noise_self": np.sqrt(1.5) * np.sqrt(np.mean(resid ** 2)),
        "S11_0": s11[0], "S11_180": s11[-1],
    }


def load_run(run_dir, particle):
    d = np.loadtxt(run_dir / "outputS.out")
    theta, s11, s12 = d[:, 0], d[:, 1], d[:, 2]
    r = {"particle": particle, "run_dir": str(run_dir.relative_to(REPO)),
         "theta": theta, "s11": s11}
    pj = run_dir / "params.json"
    if pj.exists():
        p = json.loads(pj.read_text())
        r.update(n=p["n"], k=p["k"], nrays=p["nrays"], runtime_s=p["runtime_s"],
                 material=p.get("material"))
    r.update(summarize(theta, s11, s12))
    r.update(dec3.read_details(run_dir / "details.out"))
    return r


def load_set(folder, particle):
    runs = []
    for run_dir in sorted(folder.glob("n*_k*")):
        if (run_dir / "params.json").exists() and (run_dir / "outputS.out").exists():
            runs.append(load_run(run_dir, particle))
    runs.sort(key=lambda r: (r["k"], r["n"]))
    return runs


def by_nk(runs):
    return {(round(r["n"], 2), r["k"]): r for r in runs}


def assign_noise(new20, new200, old20):
    """sigma_bin for every run (see docstring)."""
    r200 = by_nk(new200)
    for r in new20:
        twin = r200.get((round(r["n"], 2), r["k"]))
        if r["k"] == 0 and twin is not None:
            diff = (r["pol"] - twin["pol"])[1:-1]
            s20 = float(np.sqrt(np.mean(diff ** 2)) / PREFIX_FACTOR)
            r["sigma_bin"], r["sigma_source"] = s20, "20k vs 200k difference"
            twin["sigma_bin"] = s20 / np.sqrt(10)
            twin["sigma_source"] = "20k vs 200k difference / sqrt(10)"
        else:
            r["sigma_bin"], r["sigma_source"] = r["pol_noise_self"], "own 3-bin residual"
    for r in new200:
        r.setdefault("sigma_bin", r["pol_noise_self"])
        r.setdefault("sigma_source", "own 3-bin residual")
    for r in old20:
        if r["k"] == 0:
            r["sigma_bin"], r["sigma_source"] = DEC3_SIGMA20, "Dec 3 (ray-count study, 0.015)"
        else:
            r["sigma_bin"], r["sigma_source"] = r["pol_noise_self"], "own 3-bin residual"


def sigma_profile(r, s11=None):
    """Per-bin σ(θ) for run r (interior bins; NaN at the 0° and 180° rows)."""
    s11 = r["s11"] if s11 is None else s11
    th = r["theta"]
    w = np.clip(s11 * np.sin(np.radians(th)), 1e-6, None)
    f = w ** -NOISE_EXPONENT
    f[0] = f[-1] = np.nan
    f /= np.sqrt(np.nanmean(f ** 2))
    return r["sigma_bin"] * f


def significance(runs, twins200):
    for r in runs:
        twin = twins200.get((round(r["n"], 2), r["k"])) if r["nrays"] < 200_000 else None
        sig = sigma_profile(r, twin["s11"] if twin is not None and r["particle"] == "g7r100" else None)
        r["sigma_theta"] = sig
        r["sigma_175_over_mean"] = sig[-2] / r["sigma_bin"]
        pol, sm, th = r["pol"], r["pol_s3"], r["theta"]
        inside = np.arange(2, len(th) - 2)           # bins with a full 3-bin mean
        sides = {"back": inside[th[inside] >= dec3.NEG_BRANCH_MIN_ANGLE],
                 "fwd": inside[th[inside] < r["angle_s3"]]}
        for side, idx in sides.items():
            hits = [i for i in idx
                    if pol[i] < -2 * sig[i]
                    and sm[i] < -2 * np.sqrt(np.mean(sig[i - 1:i + 2] ** 2)) * SPIKE_FACTOR]
            r[f"{side}_significant"] = bool(hits)
            r[f"{side}_significant_angles"] = [float(th[i]) for i in hits]


def noise_profile(new20, new200):
    """Measured per-angle σ (k = 0, 20k) from the 20k-200k differences vs the models."""
    a200 = by_nk(new200)
    pairs = [(r, a200[(round(r["n"], 2), 0.0)]) for r in new20
             if r["k"] == 0 and (round(r["n"], 2), 0.0) in a200]
    if not pairs:
        return []
    th = pairs[0][0]["theta"]
    d = np.array([(a["pol"] - b["pol"]) / PREFIX_FACTOR for a, b in pairs])[:, 1:-1]
    model = np.array([sigma_profile(a, b["s11"]) for a, b in pairs])[:, 1:-1]
    unif = np.array([a["sigma_bin"] for a, _ in pairs])
    return [{"angle": th[j + 1], "measured_rms_7n": float(np.sqrt(np.mean(d[:, j] ** 2))),
             "uniform_sigma": float(np.sqrt(np.mean(unif ** 2))),
             "model_sigma_p0.25": float(np.sqrt(np.mean(model[:, j] ** 2)))}
            for j in range(d.shape[1])]


# ============================================================
# FRESNEL (k = 0.5 check)
# ============================================================

def fresnel_pol(theta_deg, n, k):
    m = complex(n, k)
    i = np.radians((180 - np.asarray(theta_deg, float)) / 2)
    cos_i = np.cos(i)
    cos_t = np.sqrt(1 - (np.sin(i) / m) ** 2)
    rs = abs((cos_i - m * cos_t) / (cos_i + m * cos_t)) ** 2
    rp = abs((m * cos_i - cos_t) / (m * cos_i + cos_t)) ** 2
    return (rs - rp) / (rs + rp)


def fresnel_check(runs):
    rows = []
    for r in runs:
        if r["k"] != 0.5:
            continue
        th = r["theta"]
        f = fresnel_pol(th, r["n"], r["k"])
        f[0] = f[-1] = np.nan
        f_s = running_mean3(f)
        inner = slice(1, -1)
        i_f = 1 + int(np.nanargmax(f[inner]))
        fine = np.linspace(0.1, 179.9, 17991)
        ff = fresnel_pol(fine, r["n"], r["k"])
        rows.append({
            "particle": r["particle"], "n": r["n"], "k": r["k"],
            "P_max_raw": r["P_max_raw"], "angle_raw": r["angle_raw"],
            "Fresnel_max_bin_centres": f[i_f], "Fresnel_angle_bin_centres": th[i_f],
            "raw_minus_Fresnel": r["P_max_raw"] - f[i_f],
            "P_max_s3": r["P_max_s3"], "Fresnel_max_s3": np.nanmax(f_s),
            "s3_minus_Fresnel_s3": r["P_max_s3"] - np.nanmax(f_s),
            "Fresnel_true_max": ff.max(), "Fresnel_true_angle": fine[np.argmax(ff)],
            "rms_curve_minus_Fresnel": float(np.sqrt(np.nanmean((r["pol"][inner] - f[inner]) ** 2))),
            "max_abs_curve_minus_Fresnel": float(np.nanmax(np.abs(r["pol"][inner] - f[inner]))),
            "Q_sca": r.get("Q_sca"), "Q_abs": r.get("Q_abs"),
        })
    return rows


# ============================================================
# NAMED MATERIALS ON THIS PARTICLE (Dec 8 runs)
# ============================================================

def load_materials():
    mats = []
    for d in sorted(MATERIAL_RUNS.glob(f"{PARTICLE['shape_name']}__*")):
        if not (d / "params.json").exists():
            continue
        r = load_run(d, "g7r100")
        r["material"] = json.loads((d / "params.json").read_text())["material"]
        mats.append(r)
    return mats


def compare_materials(mats, grid):
    """Each material vs the grid lines (smoothed P_max interpolated in n)."""
    ks = sorted({r["k"] for r in grid})
    ns = sorted({r["n"] for r in grid})
    rows = []
    for m in mats:
        k_near = min(ks, key=lambda g: abs(np.log10(max(g, 0.05 / 7)) - np.log10(max(m["k"], 1e-12))))
        row = {"material": m["material"], "n": m["n"], "k": m["k"], "grid_k": k_near,
               "in_grid": bool(ns[0] <= m["n"] <= ns[-1] and m["k"] <= 1),
               "P_max_raw": m["P_max_raw"], "angle_raw": m["angle_raw"],
               "P_max_s3": m["P_max_s3"], "angle_s3": m["angle_s3"]}
        for g in ks:
            line = sorted((r for r in grid if r["k"] == g), key=lambda r: r["n"])
            ok = row["in_grid"]
            row[f"grid_P_max_s3_k{g:g}"] = (np.interp(m["n"], [r["n"] for r in line],
                                                      [r["P_max_s3"] for r in line]) if ok else np.nan)
        rows.append(row)
    return rows


# ============================================================
# OUTPUT TABLES
# ============================================================

def fmt(v):
    if isinstance(v, (bool, np.bool_)):
        return "yes" if v else "no"
    if isinstance(v, (float, np.floating)):
        return "" if np.isnan(v) else f"{v:.6g}"
    return v


def write_csv(path, rows, cols=None):
    cols = cols or list(rows[0])
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({c: fmt(r.get(c, "")) for c in cols})
    print(f"wrote {path.relative_to(REPO)}")


# ============================================================
# PLOTS
# ============================================================

def k_colors(ks):
    return dec3.k_colors(ks)


def particle_panel(fig, spec, note):
    ax = fig.add_subplot(spec, projection="3d")
    if MESH.exists():
        v, f = read_off(MESH)
        draw(ax, v, f, np.abs(v).max())
    else:
        ax.axis("off")
    ax.text2D(0.5, -0.08, note, transform=ax.transAxes, ha="center", va="top",
              fontsize=8.5, color=MUTED)


def particle_note(extra=""):
    return ("Γ 7°, ρ 100% particle: Gaussian sphere\n"
            f"σ {PARTICLE['sigma']:g}, ν {PARTICLE['power_law']:g}, "
            f"degrees {PARTICLE['lmin']}–{PARTICLE['lmax']}, seed {PARTICLE['seed']}\n"
            "size parameter x = 20, solid\n5° bins" + extra)


def curves_figure(panels, key, ylabel, path, title, log=False, note=""):
    """panels: list of (title, runs). One curve per n, bold n = 1.3, 1.6, 1.9."""
    ns = sorted({r["n"] for _, rs in panels for r in rs})
    fig = plt.figure(figsize=(14, 4.6))
    gs = fig.add_gridspec(1, len(panels) + 1, width_ratios=[1] * len(panels) + [0.62], wspace=0.08)
    axes = [fig.add_subplot(gs[0, 0])]
    axes += [fig.add_subplot(gs[0, i], sharey=axes[0]) for i in range(1, len(panels))]
    for ax, (ptitle, runs) in zip(axes, panels):
        for r in sorted(runs, key=lambda r: r["n"]):
            bold = round(r["n"], 2) in BOLD_N
            inside = slice(None) if key == "s11" else slice(1, -1)
            y = r[key][inside].copy()
            if log:
                y[y <= 0] = np.nan
            ax.plot(r["theta"][inside], y, color=dec3.n_color(r["n"], ns),
                    lw=2.4 if bold else 1.0, alpha=1 if bold else 0.85,
                    label=f"n = {r['n']:.1f}", zorder=3 if bold else 2)
        ax.set_title(ptitle, color=INK, fontsize=11)
        ax.set_xlim(0, 180)
        ax.set_xticks(range(0, 181, 30))
        ax.set_xlabel("scattering angle (deg)")
        if key != "s11":
            ax.axhline(0, color=MUTED, lw=0.8, zorder=1)
        if log:
            ax.set_yscale("log")
    for ax in axes[1:]:
        ax.tick_params(labelleft=False)
    axes[0].set_ylabel(ylabel)
    h, l = axes[0].get_legend_handles_labels()
    axes[-1].legend(h, l, loc="upper right", fontsize=8.5,
                    title="bold: n = 1.3, 1.6, 1.9", title_fontsize=8)
    particle_panel(fig, gs[0, -1], particle_note(note))
    fig.suptitle(title, x=0.06, ha="left", color=INK, fontsize=12)
    fig.savefig(path, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"wrote {path.relative_to(REPO)}")


def band(ax, runs, key, color, scale):
    line = sorted(runs, key=lambda r: r["n"])
    x = np.array([r["n"] for r in line])
    y = np.array([r[key] for r in line])
    e = np.array([r["sigma_bin"] * scale for r in line])
    ax.fill_between(x, y - e, y + e, color=color, alpha=0.15, lw=0)


def fig3(fig_runs, mats, path):
    ks = sorted({r["k"] for r in fig_runs})
    colors = k_colors(ks)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.3))
    dec3.lines_vs_n(a1, fig_runs, "P_max_s3", ks, colors)
    dec3.lines_vs_n(a2, fig_runs, "angle_s3", ks, colors, err=2.5)
    for k in ks:
        band(a1, [r for r in fig_runs if r["k"] == k], "P_max_s3", colors[k], SPIKE_FACTOR)
    a1.set_ylabel("P_max (3-bin running mean of −S12/S11)")
    a2.set_ylabel("angle of P_max (deg, 3-bin running mean)")
    for m in mats:
        if not m["in_grid"]:
            continue
        for ax, key in ((a1, "P_max_s3"), (a2, "angle_s3")):
            ax.plot(m["n"], m[key], "D", mfc="white", mec=colors[m["grid_k"]], mew=1.6,
                    ms=6, zorder=4)
    a1.plot([], [], "D", mfc="white", mec=MUTED, mew=1.6, ms=6,
            label="named material on this particle (Dec 8 runs; edge colour = nearest k)")
    h, l = a1.get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=4, fontsize=8.5, bbox_to_anchor=(0.5, -0.06))
    fig.suptitle("Polarization maximum vs real part n, Γ 7°, ρ 100% particle   (P_max after a "
                 "3-bin running mean; k = 0 from 200k-ray runs, k = 0.05 and 0.5 from 20k;\n"
                 "shaded: ±1σ noise of the smoothed value; angle band = ±½ bin; "
                 "grey verticals: n = 1.3, 1.6, 1.9)", x=0.06, ha="left", color=INK, fontsize=11)
    fig.tight_layout()
    fig.savefig(path, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"wrote {path.relative_to(REPO)}")


def fig4(fig_runs, k0_20k, path):
    ks = sorted({r["k"] for r in fig_runs})
    colors = k_colors(ks)
    k0 = [r for r in fig_runs if r["k"] == 0]
    s200 = float(np.median([r["sigma_bin"] for r in k0]))
    s20 = float(np.median([r["sigma_bin"] for r in k0_20k]))
    fig, (a1, a2, a3) = plt.subplots(1, 3, figsize=(15, 4.3))
    not_sig = lambda side: (lambda r: not r[f"{side}_significant"])   # noqa: E731
    for ax in (a1, a3):
        ax.axhspan(-s200, s200, color="#e2e1dc", lw=0, zorder=0)
        ax.axhspan(-s20, s20, color="#f1f0ec", lw=0, zorder=-1)
        ax.axhline(0, color=MUTED, lw=0.8, zorder=1)
    dec3.lines_vs_n(a1, fig_runs, "P_min_back", ks, colors, hollow=not_sig("back"))
    ref = sorted(k0_20k, key=lambda r: r["n"])
    for ax, key in ((a1, "P_min_back"), (a3, "P_min_fwd")):
        ax.plot([r["n"] for r in ref], [r[key] for r in ref], ":", color=colors[0.0], lw=1.4,
                marker="x", ms=5, label="k = 0 at 20k rays", zorder=2)
    a1.set_ylabel("min(−S12/S11) at angles ≥ 90°")
    a1.set_title("backscatter side", color=INK, fontsize=10.5)
    dec3.lines_vs_n(a2, fig_runs, "inversion_angle", ks, colors, hollow=not_sig("back"))
    a2.set_ylabel("inversion angle (deg)")
    a2.set_title("backscatter inversion angle", color=INK, fontsize=10.5)
    missing = [r for r in fig_runs if np.isnan(r["inversion_angle"])]
    if missing:
        a2.text(0.5, 0.03, f"{len(missing)} of {len(fig_runs)} runs never go negative "
                "after P_max (no point)", transform=a2.transAxes, fontsize=8, color=MUTED,
                ha="center", va="bottom")
    dec3.lines_vs_n(a3, k0, "P_min_fwd", [0.0], colors, hollow=not_sig("fwd"))
    a3.set_ylabel("min(−S12/S11) at angles < angle of P_max")
    a3.set_title("forward side, before P_max (k = 0 only)", color=INK, fontsize=10.5)
    lo = min(-0.08, min(r["P_min_back"] for r in fig_runs + k0_20k) - 0.01,
             min(r["P_min_fwd"] for r in k0 + k0_20k) - 0.01)
    a1.set_ylim(lo, 0.17)
    a3.set_ylim(lo, 0.05)
    a1.legend(loc="upper left", fontsize=8.5)
    a3.legend(loc="upper left", fontsize=8.5)
    fig.suptitle("Negative polarization vs n, Γ 7°, ρ 100% particle   (k = 0: 200k rays, dotted = "
                 "same points at 20k; bands: average ±1σ per bin at 200k (dark) and 20k (light);\n"
                 "bins near 180° are ~1.7× noisier than the band; open markers: no bin below −2σ(θ) "
                 "that is more than a single-bin spike)",
                 x=0.06, ha="left", color=INK, fontsize=11)
    fig.tight_layout()
    fig.savefig(path, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"wrote {path.relative_to(REPO)}")


def fig5(new_runs, old_runs, path):
    """New particle (solid) vs screening particle (dashed), one colour per k."""
    ks = sorted({r["k"] for r in new_runs})
    colors = k_colors(ks)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.3))
    for ax, key in ((a1, "P_max_s3"), (a2, "angle_s3")):
        for k in ks:
            for runs, ls, mk, lab in ((new_runs, "-", "o", "Γ 7°, ρ 100%"),
                                      (old_runs, "--", "s", "screening (Γ 27°, ρ 90%)")):
                line = sorted((r for r in runs if r["k"] == k), key=lambda r: r["n"])
                ax.plot([r["n"] for r in line], [r[key] for r in line], ls, marker=mk,
                        color=colors[k], lw=2 if ls == "-" else 1.4, ms=5 if ls == "-" else 4,
                        mfc=colors[k] if ls == "-" else "white")
        ax.set_xticks([1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9])
        ax.set_xlabel("real part n")
    a1.set_ylabel("P_max (3-bin running mean)")
    a2.set_ylabel("angle of P_max (deg)")
    from matplotlib.lines import Line2D
    handles = [Line2D([], [], color=colors[k], lw=2, label=f"k = {k:g}") for k in ks]
    handles += [Line2D([], [], color=MUTED, lw=2, ls="-", marker="o", label="Γ 7°, ρ 100% (this sweep)"),
                Line2D([], [], color=MUTED, lw=1.4, ls="--", marker="s", mfc="white",
                       label="screening particle (Dec 3)")]
    fig.legend(handles=handles, loc="lower center", ncol=5, fontsize=8.5, bbox_to_anchor=(0.5, -0.06))
    fig.suptitle("The two particles compared: P_max after a 3-bin running mean   (k = 0: Γ 7° "
                 "particle at 200k rays, screening particle at 20k; others 20k)",
                 x=0.06, ha="left", color=INK, fontsize=11)
    fig.tight_layout()
    fig.savefig(path, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"wrote {path.relative_to(REPO)}")


def fig6(k0_20k, k0_200k, path):
    """k = 0 curves at 20k vs 200k rays for n = 1.3, 1.6, 1.9."""
    a20, a200 = by_nk(k0_20k), by_nk(k0_200k)
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.2), sharey=True)
    for ax, n in zip(axes, BOLD_N):
        r20, r200 = a20.get((n, 0.0)), a200.get((n, 0.0))
        for r, col, lw, lab in ((r20, "#86b6ef", 1.2, "20,000 rays"),
                                (r200, "#0d366b", 2.2, "200,000 rays")):
            if r is None:
                continue
            ax.plot(r["theta"][1:-1], r["pol"][1:-1], color=col, lw=lw, label=lab,
                    marker="o" if lw < 2 else None, ms=2.5)
            ax.plot(r["angle_raw"], r["P_max_raw"], "^", color=col, ms=8, mfc="white", mew=1.5)
            ax.plot(r["angle_s3"], r["P_max_s3"], "*", color=col, ms=11)
        ax.axhline(0, color=MUTED, lw=0.8)
        ax.set_xlim(0, 180)
        ax.set_xticks(range(0, 181, 30))
        ax.set_xlabel("scattering angle (deg)")
        txt = []
        for r, lab in ((r20, "20k"), (r200, "200k")):
            if r is not None:
                txt.append(f"{lab}: raw {r['P_max_raw']:.3f} @ {r['angle_raw']:.0f}°, "
                           f"smoothed {r['P_max_s3']:.3f} @ {r['angle_s3']:.0f}°")
        ax.set_title(f"n = {n:.1f}, k = 0", color=INK, fontsize=11)
        ax.text(0.02, 0.02, "\n".join(txt), transform=ax.transAxes, fontsize=7.8,
                color=MUTED, va="bottom")
    axes[0].set_ylabel("−S12/S11")
    axes[0].plot([], [], "^", color=MUTED, mfc="white", label="raw P_max (one bin)")
    axes[0].plot([], [], "*", color=MUTED, ms=10, label="smoothed P_max (3-bin mean)")
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=4, fontsize=8.5, bbox_to_anchor=(0.5, -0.05))
    fig.suptitle("k = 0 on the Γ 7°, ρ 100% particle: 20,000 vs 200,000 rays (same ray seed; "
                 "5° bins)", x=0.06, ha="left", color=INK, fontsize=12)
    fig.tight_layout()
    fig.savefig(path, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"wrote {path.relative_to(REPO)}")


def fig7(path):
    """k = 0.5 on both particles: all scattering orders vs single reflection only
    (diag_single_reflection.py) vs Fresnel, n = 1.3, 1.6, 1.9."""
    diag = HERE / "diag_single_reflection"
    if not diag.exists():
        return
    fig, axes = plt.subplots(2, 3, figsize=(15, 6.4), sharex=True,
                             gridspec_kw={"height_ratios": [2.2, 1]})
    cols = {"g7r100": "#0d366b", "screening": "#c2410c"}
    for j, n in enumerate(BOLD_N):
        name = f"n{n:.2f}_k0.500"
        top, bot = axes[0, j], axes[1, j]
        th_f = np.linspace(1, 179, 357)
        top.plot(th_f, fresnel_pol(th_f, n, 0.5), color="#9a9893", lw=5, alpha=0.5,
                 label="Fresnel, single reflection")
        for part, src in (("g7r100", RUNS20), ("screening", DEC3)):
            for d, ls, lab in ((src / name, "-", "all orders"),
                               (diag / f"{part}_{name}", ":", "single reflection only")):
                if not (d / "outputS.out").exists():
                    continue
                o = np.loadtxt(d / "outputS.out")[1:-1]
                th, pol = o[:, 0], -o[:, 2] / o[:, 1]
                plab = "Γ 7°, ρ 100%" if part == "g7r100" else "screening"
                top.plot(th, pol, ls, color=cols[part], lw=1.8, label=f"{plab}: {lab}")
                bot.plot(th, pol - fresnel_pol(th, n, 0.5), ls, color=cols[part], lw=1.6)
        top.set_title(f"n = {n:.1f}, k = 0.5", color=INK, fontsize=11)
        bot.axhline(0, color=MUTED, lw=0.8)
        bot.set_ylim(-0.13, 0.05)
        bot.set_xlabel("scattering angle (deg)")
        bot.set_xlim(0, 180)
        bot.set_xticks(range(0, 181, 30))
    axes[0, 0].set_ylabel("−S12/S11")
    axes[1, 0].set_ylabel("minus Fresnel")
    h, l = axes[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=5, fontsize=8.5, bbox_to_anchor=(0.5, -0.04))
    fig.suptitle("k = 0.5: the Γ 7° particle falls below Fresnel because of light that touches the "
                 "surface more than once (20k rays; dotted: sirismp max_scattering 1)",
                 x=0.06, ha="left", color=INK, fontsize=12)
    fig.tight_layout()
    fig.savefig(path, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"wrote {path.relative_to(REPO)}")


# ============================================================
# MAIN
# ============================================================

def main():
    np.seterr(divide="ignore", invalid="ignore")
    new20 = load_set(RUNS20, "g7r100")
    new200 = load_set(RUNS200, "g7r100")
    old20 = load_set(DEC3, "screening")
    if not new20:
        sys.exit("no finished runs in runs/rays20k/")
    assign_noise(new20, new200, old20)
    significance(new20 + new200 + old20, by_nk(new200))

    k0_20k = [r for r in new20 if r["k"] == 0]
    k0_200k = [r for r in new200 if r["k"] == 0]
    have200 = {round(r["n"], 2) for r in k0_200k}
    # figure set: k = 0 from 200k where available, else 20k
    fig_runs = [r for r in new20 if not (r["k"] == 0 and round(r["n"], 2) in have200)] + k0_200k
    fig_runs.sort(key=lambda r: (r["k"], r["n"]))

    PLOTS.mkdir(exist_ok=True)
    write_csv(HERE / "results.csv", new20 + new200 + old20, COLUMNS)
    npf = noise_profile(new20, new200)
    if npf:
        write_csv(HERE / "noise_profile.csv", npf)

    pm = []
    a200 = by_nk(k0_200k)
    for r in k0_20k:
        t = a200.get((round(r["n"], 2), 0.0), {})
        pm.append({"n": r["n"],
                   "raw_20k": r["P_max_raw"], "angle_raw_20k": r["angle_raw"],
                   "s3_20k": r["P_max_s3"], "angle_s3_20k": r["angle_s3"],
                   "raw_200k": t.get("P_max_raw", np.nan), "angle_raw_200k": t.get("angle_raw", np.nan),
                   "s3_200k": t.get("P_max_s3", np.nan), "angle_s3_200k": t.get("angle_s3", np.nan),
                   "raw_minus_s3_20k": r["raw_minus_s3"], "raw_minus_s3_200k": t.get("raw_minus_s3", np.nan),
                   "sigma_bin_20k": r["sigma_bin"], "sigma_bin_200k": t.get("sigma_bin", np.nan)})
    write_csv(HERE / "pmax_raw_vs_smoothed.csv", pm)
    fc = fresnel_check(new20 + old20)
    if fc:
        write_csv(HERE / "fresnel_check.csv", fc)
    mats = compare_materials(load_materials(), fig_runs)
    if mats:
        write_csv(HERE / "materials_compare.csv", mats)

    tag = "\nk = 0: 200,000 rays; k = 0.05, 0.5: 20,000" if k0_200k else "\n20,000 rays"
    panels = [(f"k = {k:g}" + (" (200k rays)" if k == 0 and k0_200k else " (20k rays)"),
               [r for r in fig_runs if r["k"] == k]) for k in sorted({r["k"] for r in fig_runs})]
    curves_figure(panels, "pol", "−S12/S11", PLOTS / "fig1_pol_vs_angle.png",
                  "Degree of linear polarization vs scattering angle, Γ 7°, ρ 100% particle",
                  note=tag)
    curves_figure(panels, "s11", "S11 (normalized)", PLOTS / "fig2_s11_vs_angle.png",
                  "Phase function S11 vs scattering angle, Γ 7°, ρ 100% particle", log=True,
                  note=tag)
    fig3(fig_runs, mats, PLOTS / "fig3_pmax_vs_n.png")
    fig4(fig_runs, k0_20k, PLOTS / "fig4_negative_branch.png")
    fig5(fig_runs, old20, PLOTS / "fig5_compare_particles.png")
    if k0_200k:
        fig6(k0_20k, k0_200k, PLOTS / "fig6_noise_k0.png")
    fig7(PLOTS / "fig7_k05_fresnel.png")

    print(f"\n{'set':10s} {'run':14s} {'raw':>6s} {'@':>4s} {'s3':>6s} {'@':>4s} {'σbin':>6s} "
          f"{'back':>7s} {'@':>4s} {'sig':>3s} {'fwd':>7s} {'@':>4s} {'sig':>3s}")
    for r in new20 + new200 + old20:
        print(f"{r['particle'][:4] + '/' + str(r['nrays'] // 1000) + 'k':10s} "
              f"{Path(r['run_dir']).name:14s} {r['P_max_raw']:6.3f} {r['angle_raw']:4.0f} "
              f"{r['P_max_s3']:6.3f} {r['angle_s3']:4.0f} {r['sigma_bin']:6.4f} "
              f"{r['P_min_back']:7.3f} {r['angle_P_min_back']:4.0f} "
              f"{'Y' if r['back_significant'] else '-':>3s} {r['P_min_fwd']:7.3f} "
              f"{r['angle_P_min_fwd']:4.0f} {'Y' if r['fwd_significant'] else '-':>3s}")


if __name__ == "__main__":
    main()
