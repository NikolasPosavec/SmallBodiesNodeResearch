"""
Plots and numbers for the Γ/ρ shape sweep (steps 4 and 5 of the task).

Reads the finished runs in sweeps/gamma_rho/runs/x<size>/<shape>__<material>/
(a run counts once its params.json exists) and writes, in sweeps/gamma_rho/plots/:

  x = 20
    fig1_pol_x20.png         −S12/S11 vs angle, one row per material,
                             left Γ series (ρ ≈ 80%), right ρ series (Γ = 7°)
    fig2_pmax_x20.png        P_max vs Γ and vs ρ, one line per material,
                             ±0.015 noise shading
    fig3_yardstick.png       Γ 7°, ρ 80% with GS seeds 1-3, pyroxene and water ice
  sizes (x = 20, 200, 2000; drawn once those runs exist)
    fig4_pmax_sizes.png      P_max vs Γ, one line per size, one panel per material
    fig5_pol_sizes.png       −S12/S11 vs angle for Γ 7°, ρ 80% at the three sizes,
                             one panel per material, with the Fresnel single-
                             reflection curve and Danielle's x = 200 near-sphere run

and, in sweeps/gamma_rho/:
  pmax_table.csv     P_max and its angle for every run
  shape_effect.csv   per material and size: spread across shapes (P_max range,
                     rms of curves about their mean), rms distance from Fresnel,
                     2·k·x, the seed-to-seed yardstick where available

−S12/S11 is compared inside 5°-175° (0° and 180° are half-width bins).
Noise: ±0.015 per 5° bin at 20,000 rays (Nov 10 ray-count study; n × k sweep).

Usage:
    python3 sweeps/gamma_rho/plot_gamma_rho.py
"""

import csv
import json
from itertools import combinations
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
RUNS = HERE / "runs"
PLOTS = HERE / "plots"
SETTINGS = HERE / "settings.csv"
DANIELLE = REPO / "multi-particle" / "example" / "batch_runs"

NOISE = 0.015
INNER = (5, 175)          # angle range used for curve comparisons

MATERIALS = [  # name, folder, n, k, Danielle's x=200 folder
    ("Amorphous carbon", "amorphous_carbon", 2.14, 0.805, "amorphous_carbon_200"),
    ("Iron-rich pyroxene", "iron_rich_pyroxene", 1.675, 0.0212, "iron_rich_pyroxene_200"),
    ("Olivine", "olivine", 1.743, 0.066, "olivine_200"),
    ("Water ice", "water_ice", 1.308, 1.43e-8, "water_ice_200"),
]
SIZES = [20, 200, 2000]

# Reference palette (dataviz skill): categorical for materials, one blue ramp
# (light -> dark) for ordered Γ / ρ / size values.
MAT_COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600"]
MAT_MARKERS = ["o", "s", "^", "D"]
RAMP6 = ["#84b9f3", "#519ced", "#257de0", "#1b64be", "#0f4a96", "#0e3d7e"]
RAMP3 = ["#84b9f3", "#2370cd", "#0e3d7e"]
INK, INK2, GRID = "#191919", "#666666", "#e7e7e7"

plt.rcParams.update({
    "font.size": 10, "axes.edgecolor": "#c2c2c2", "axes.labelcolor": INK2,
    "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.6, "axes.spines.top": False,
    "axes.spines.right": False, "legend.frameon": False, "lines.linewidth": 2,
})


# ------------------------------------------------------------ data

def shape_rows():
    rows = {}
    for r in csv.DictReader(SETTINGS.open()):
        name = f"G{int(r['target_gamma_deg']):02d}_R{int(float(r['target_rho_pct'])):03d}"
        name += f"_seed{r['seed']}" if int(r["seed"]) != 1 else ""
        # G07_R080 is in both the Γ and the ρ series: keep every membership
        rows.setdefault(name, {**r, "series_set": set()})["series_set"].add(r["series"])
    return rows


def load(size, shape, folder):
    d = RUNS / f"x{size}" / f"{shape}__{folder}"
    if not (d / "params.json").exists():
        return None
    out = np.loadtxt(d / "outputS.out")
    theta, s11, s12 = out[:, 0], out[:, 1], out[:, 2]
    p = json.loads((d / "params.json").read_text())
    return {"theta": theta, "pol": np.divide(-s12, s11, out=np.zeros_like(s11), where=s11 != 0), "runtime_s": p.get("runtime_s")}


def inner(theta):
    return (theta >= INNER[0]) & (theta <= INNER[1])


def curve(run):
    """(θ, −S12/S11) inside 5°-175°: the 0° and 180° half-width bins get few
    rays and are zero by symmetry, so they are left out of every plot."""
    m = inner(run["theta"])
    return run["theta"][m], run["pol"][m]


def pmax(run):
    m = inner(run["theta"])
    i = np.argmax(run["pol"][m])
    return run["pol"][m][i], run["theta"][m][i]


def fresnel_pol(theta, m):
    """−S12/S11 for one surface reflection at scattering angle θ (deg)."""
    i = np.radians((180 - np.asarray(theta, float)) / 2)
    cos_i = np.cos(i)
    cos_t = np.sqrt(1 - (np.sin(i) / m) ** 2 + 0j)
    rs = abs((cos_i - m * cos_t) / (cos_i + m * cos_t)) ** 2
    rp = abs((m * cos_i - cos_t) / (m * cos_i + cos_t)) ** 2
    return (rs - rp) / (rs + rp)


def danielle_200(folder, theta5):
    """Danielle's x = 200 run (1° bins, near-sphere) rebinned to our 5° bins."""
    f = DANIELLE / folder / "outputS.out"
    if not f.exists():
        return None
    d = np.loadtxt(f)
    th, s11, s12 = d[:, 0], d[:, 1], d[:, 2]
    w = np.sin(np.radians(th)) + 1e-12          # solid-angle weight
    pol = []
    for c in theta5:
        m = np.abs(th - c) < 2.5                 # 1° bins centred on integers
        pol.append(-(s12[m] * w[m]).sum() / (s11[m] * w[m]).sum())
    return np.array(pol)


def rms(a, b, theta):
    m = inner(theta)
    return float(np.sqrt(np.mean((a[m] - b[m]) ** 2)))


# ------------------------------------------------------------ figures

def style_pol_axis(ax, ylabel=True):
    ax.set_xlim(0, 180)
    ax.set_xticks(range(0, 181, 30))
    ax.axhline(0, color="#c2c2c2", lw=0.8)
    ax.set_xlabel("scattering angle (deg)")
    if ylabel:
        ax.set_ylabel("−S12/S11")


def fig1(shapes, data):
    gam = sorted((n for n, r in shapes.items() if "gamma" in r["series_set"]),
                 key=lambda n: float(shapes[n]["gamma_deg"]))
    rho = sorted((n for n, r in shapes.items() if "rho" in r["series_set"]),
                 key=lambda n: float(shapes[n]["rho_pct"]))
    fig, axes = plt.subplots(4, 2, figsize=(11, 14), sharex=True)
    for row, (mname, folder, n, k, _) in enumerate(MATERIALS):
        for col, (names, key, unit, head) in enumerate([
                (gam, "gamma_deg", "°", "Γ series (ρ ≈ 80%)"),
                (rho, "rho_pct", "%", "ρ series (Γ = 7°)")]):
            ax = axes[row, col]
            for i, name in enumerate(names):
                run = data.get((20, name, folder))
                if run is None:
                    continue
                v = float(shapes[name][key])
                lab = f"Γ {v:.0f}°" if key == "gamma_deg" else f"ρ {v:.0f}%"
                ax.plot(*curve(run), color=RAMP6[i], label=lab)
            th = np.linspace(0, 180, 361)
            ax.plot(th, fresnel_pol(th, complex(n, k)), color=INK2, ls=":", lw=1.0,
                    label="Fresnel, 1 reflection")
            style_pol_axis(ax, ylabel=(col == 0))
            ax.set_title(f"{mname} (n = {n}, k = {k:g}) — {head}", fontsize=10, color=INK)
            if row == 0:
                ax.legend(fontsize=8, ncol=2, loc="upper right")
    fig.suptitle("−S12/S11 at x = 20 across Γ and ρ (20,000 rays, 5° bins, 5°-175°; "
                 f"noise ≈ ±{NOISE} per bin)", color=INK, y=0.995)
    fig.tight_layout()
    save(fig, "fig1_pol_x20.png")


def fig2(shapes, data):
    gam = sorted((float(r["gamma_deg"]), n) for n, r in shapes.items()
                 if "gamma" in r["series_set"])
    rho = sorted((float(r["rho_pct"]), n) for n, r in shapes.items()
                 if "rho" in r["series_set"])
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), sharey=True)
    for ax, series, xl in [(axes[0], gam, "correlation angle Γ (deg), ρ ≈ 80%"),
                           (axes[1], rho, "roughness ratio ρ (%), Γ = 7°")]:
        for j, (mname, folder, *_rest) in enumerate(MATERIALS):
            pts = [(x, pmax(data[(20, nm, folder)])[0]) for x, nm in series
                   if (20, nm, folder) in data]
            if not pts:
                continue
            x, y = map(np.array, zip(*pts))
            ax.fill_between(x, y - NOISE, y + NOISE, color=MAT_COLORS[j], alpha=0.15, lw=0)
            ax.plot(x, y, color=MAT_COLORS[j], marker=MAT_MARKERS[j], ms=7, label=mname)
            ax.annotate(mname, (x[-1], y[-1]), xytext=(6, 0), textcoords="offset points",
                        va="center", fontsize=8, color=INK2)
        ax.set_xlabel(xl)
    axes[0].set_ylabel("P_max = max(−S12/S11)")
    # Legend in one row under the panels, so it doesn't cover the low ice points.
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, fontsize=9, loc="lower center", ncol=len(labels))
    for ax in axes:
        ax.margins(x=0.15)
    fig.suptitle(f"Maximum polarization at x = 20 (shading ±{NOISE} = noise per 5° bin)",
                 color=INK)
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    save(fig, "fig2_pmax_x20.png")


def yardstick(data):
    """Seeds 1-3 at Γ 7°, ρ 80%: returns {material: stats} and draws fig3."""
    seeds = [("G07_R080", 1), ("G07_R080_seed2", 2), ("G07_R080_seed3", 3)]
    out = {}
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6), sharey=True)
    for ax, (mname, folder, *_rest) in zip(axes, [MATERIALS[1], MATERIALS[3]]):
        runs = [(s, data.get((20, nm, folder))) for nm, s in seeds]
        runs = [(s, r) for s, r in runs if r is not None]
        for i, (s, r) in enumerate(runs):
            ax.plot(*curve(r), color=RAMP3[i], label=f"GS seed {s}")
        style_pol_axis(ax, ylabel=(ax is axes[0]))
        ax.set_title(f"{mname}, Γ 7°, ρ ≈ 80%", fontsize=10, color=INK)
        ax.legend(fontsize=9)
        if len(runs) == 3:
            th = runs[0][1]["theta"]
            pm = [pmax(r)[0] for _, r in runs]
            pair = [rms(a["pol"], b["pol"], th) for (_, a), (_, b) in combinations(runs, 2)]
            out[mname] = {"pmax_seeds": pm, "pmax_range": max(pm) - min(pm),
                          "rms_pair_mean": float(np.mean(pair))}
            ax.text(0.02, 0.86, f"P_max {', '.join(f'{v:.3f}' for v in pm)}\n"
                    f"mean pairwise rms difference {np.mean(pair):.3f}",
                    transform=ax.transAxes, fontsize=8, color=INK2)
    fig.suptitle("Yardstick: same statistics, different particle (x = 20)", color=INK)
    fig.tight_layout()
    save(fig, "fig3_yardstick.png")
    return out


def fig4(shapes, data):
    gam = [("G07_R080", 7), ("G20_R080", 20), ("G50_R080", 50)]
    if not any((s, "G50_R080", m[1]) in data for s in (200, 2000) for m in MATERIALS):
        return
    fig, axes = plt.subplots(1, 4, figsize=(17, 4.4), sharey=True)
    for ax, (mname, folder, n, k, _) in zip(axes, MATERIALS):
        for i, size in enumerate(SIZES):
            pts = [(g, pmax(data[(size, nm, folder)])[0]) for nm, g in gam
                   if (size, nm, folder) in data]
            if not pts:
                continue
            x, y = map(np.array, zip(*pts))
            ax.fill_between(x, y - NOISE, y + NOISE, color=RAMP3[i], alpha=0.15, lw=0)
            ax.plot(x, y, color=RAMP3[i], marker="o", ms=7, label=f"x = {size}")
            r10 = data.get((size, "G07_R010", folder))
            if r10 is not None:
                ax.plot([7], [pmax(r10)[0]], marker="o", ms=8, mfc="white", mec=RAMP3[i],
                        mew=1.8, ls="none",
                        label="Γ 7°, ρ 10% (hollow)" if i == 0 else None)
        ax.set_title(f"{mname} (k = {k:g})", fontsize=10, color=INK)
        ax.set_xlabel("Γ (deg), ρ ≈ 80%")
        ax.set_xticks([7, 20, 50])
    axes[0].set_ylabel("P_max")
    axes[0].legend(fontsize=8, loc="lower left")
    fig.suptitle(f"P_max vs Γ at three sizes (shading ±{NOISE})", color=INK)
    fig.tight_layout()
    save(fig, "fig4_pmax_sizes.png")


def fig5(data):
    shape = "G07_R080"
    if not any((s, shape, m[1]) in data for s in (200, 2000) for m in MATERIALS):
        return
    fig, axes = plt.subplots(2, 2, figsize=(12, 9), sharex=True, sharey=True)
    for ax, (mname, folder, n, k, dfolder) in zip(axes.flat, MATERIALS):
        th5 = None
        for i, size in enumerate(SIZES):
            r = data.get((size, shape, folder))
            if r is None:
                continue
            th5 = r["theta"]
            ax.plot(*curve(r), color=RAMP3[i],
                    label=f"x = {size}  (2kx = {2 * k * size:.3g})")
        th = np.linspace(0, 180, 361)
        ax.plot(th, fresnel_pol(th, complex(n, k)), color=INK, ls=":", lw=1.4,
                label="Fresnel, 1 reflection")
        if th5 is not None:
            dan = danielle_200(dfolder, th5)
            if dan is not None:
                m = inner(th5)
                ax.plot(th5[m], dan[m], color="#9c9c9c", ls="--", lw=1.4,
                        label="Danielle x = 200, near-sphere")
        style_pol_axis(ax, ylabel=ax in axes[:, 0])
        ax.set_title(f"{mname} (n = {n}, k = {k:g}), Γ 7°, ρ 80%", fontsize=10, color=INK)
        ax.legend(fontsize=8, loc="upper right")
    fig.suptitle("Size dependence of −S12/S11 (one particle shape, three sizes)", color=INK)
    fig.tight_layout()
    save(fig, "fig5_pol_sizes.png")


def save(fig, name):
    PLOTS.mkdir(exist_ok=True)
    fig.savefig(PLOTS / name, dpi=130, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"wrote {(PLOTS / name).relative_to(REPO)}")


# ------------------------------------------------------------ tables

def tables(shapes, data, yard):
    with (HERE / "pmax_table.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["size_parameter", "shape", "series", "gamma_deg", "rho_pct", "gs_seed",
                    "material", "k", "max_pol", "angle_max_pol", "rms_vs_fresnel",
                    "runtime_s"])
        for (size, name, folder), r in sorted(data.items()):
            s = shapes[name]
            mname, _, n, k, _ = next(m for m in MATERIALS if m[1] == folder)
            p, a = pmax(r)
            w.writerow([size, name, "+".join(sorted(s["series_set"])), s["gamma_deg"], s["rho_pct"], s["seed"],
                        mname, k, f"{p:.4f}", f"{a:g}",
                        f"{rms(r['pol'], fresnel_pol(r['theta'], complex(n, k)), r['theta']):.4f}",
                        r["runtime_s"]])

    rows = []
    groups = {
        "gamma (rho 80%)": [n for n, r in shapes.items() if "gamma" in r["series_set"]],
        "rho (gamma 7)": [n for n, r in shapes.items() if "rho" in r["series_set"]],
        "size set (G7/G20/G50 rho80 + G7 rho10)": ["G07_R080", "G20_R080", "G50_R080",
                                                    "G07_R010"],
    }
    for size in SIZES:
        for mname, folder, n, k, dfolder in MATERIALS:
            for gname, names in groups.items():
                if size != 20 and not gname.startswith("size"):
                    continue
                runs = [data[(size, nm, folder)] for nm in names if (size, nm, folder) in data]
                if len(runs) < 2:
                    continue
                th = runs[0]["theta"]
                pm = [pmax(r)[0] for r in runs]
                stack = np.array([r["pol"] for r in runs])
                spread = float(np.sqrt(np.mean((stack - stack.mean(0))[:, inner(th)] ** 2)))
                fr = fresnel_pol(th, complex(n, k))
                to_fresnel = [rms(r["pol"], fr, th) for r in runs]
                row = {"size_parameter": size, "material": mname, "k": k,
                       "two_k_x": round(2 * k * size, 4), "shape_group": gname,
                       "n_shapes": len(runs),
                       "pmax_min": round(min(pm), 4), "pmax_max": round(max(pm), 4),
                       "pmax_range": round(max(pm) - min(pm), 4),
                       "rms_spread_about_mean": round(spread, 4),
                       "rms_vs_fresnel_mean": round(float(np.mean(to_fresnel)), 4),
                       "yardstick_pmax_range": "", "yardstick_rms_pair": ""}
                if size == 20 and mname in yard:
                    row["yardstick_pmax_range"] = round(yard[mname]["pmax_range"], 4)
                    row["yardstick_rms_pair"] = round(yard[mname]["rms_pair_mean"], 4)
                if size == 200 and gname.startswith("size"):
                    dan = danielle_200(dfolder, th)
                    r80 = data.get((200, "G07_R080", folder))
                    if dan is not None and r80 is not None:
                        row["danielle_x200_pmax"] = round(float(np.max(dan[inner(th)])), 4)
                        row["rms_G07R080_vs_danielle_x200"] = round(rms(r80["pol"], dan, th), 4)
                rows.append(row)
    cols = list(dict.fromkeys(k for r in rows for k in r))
    with (HERE / "shape_effect.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {(HERE / 'pmax_table.csv').relative_to(REPO)}, "
          f"{(HERE / 'shape_effect.csv').relative_to(REPO)}")


def main():
    shapes = shape_rows()
    data = {}
    for size in SIZES:
        for name in shapes:
            for _, folder, *_r in MATERIALS:
                run = load(size, name, folder)
                if run is not None:
                    data[(size, name, folder)] = run
    print(f"{len(data)} finished runs")
    fig1(shapes, data)
    fig2(shapes, data)
    yard = yardstick(data)
    fig4(shapes, data)
    fig5(data)
    tables(shapes, data, yard)


if __name__ == "__main__":
    main()
