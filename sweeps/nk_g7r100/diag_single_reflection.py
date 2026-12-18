"""
Diagnostic for the k = 0.5 runs: why does the Γ 7°, ρ 100% particle miss the
Fresnel curve when the screening particle matches it?

Hypothesis: on the rough particle, light reflected at grazing incidence (small
scattering angles) often hits a neighbouring bump and is reflected again; two
reflections change the polarization. Test: rerun with `max_scattering 1`, so a
ray is killed at its second surface interaction (physicsengine.hpp: n_scattering
is incremented at every surface hit and kill_ray() stops rays with
n_scattering > max_scattering). Only light reflected exactly once is then
scattered, and its −S12/S11 must equal the Fresnel value at i = (180° − θ)/2 for
any shape. The input is otherwise the sweep run's input.in, unchanged.

Runs n = 1.3, 1.6, 1.9 at k = 0.5 (and k = 0.05, for the share of singly
reflected light), 20,000 rays, on both particles:
    sweeps/nk_g7r100/diag_single_reflection/<particle>_<run>/
and prints, per run: Q_sca with all orders and with single reflection only, and
the rms / max deviation from Fresnel of both curves (interior bins).

Usage:
    python3 sweeps/nk_g7r100/diag_single_reflection.py
"""

import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
from analyze_g7r100 import fresnel_pol  # noqa: E402

SIRISMP = REPO / "multi-particle" / "sirismp"
OUT = HERE / "diag_single_reflection"
SOURCES = {"g7r100": HERE / "runs" / "rays20k", "screening": REPO / "sweeps" / "nk"}
RUNS = ["n1.30_k0.500", "n1.60_k0.500", "n1.90_k0.500",
        "n1.30_k0.050", "n1.60_k0.050", "n1.90_k0.050"]   # k = 0.05: share of single reflection only


def q_sca(details):
    for line in Path(details).read_text().splitlines():
        if line.startswith("Q_sca"):
            return float(line.split(":")[1])


def deviation(run_dir, n, k):
    d = np.loadtxt(run_dir / "outputS.out")[1:-1]
    th, pol = d[:, 0], -d[:, 2] / d[:, 1]
    diff = pol - fresnel_pol(th, n, k)
    ok = np.isfinite(diff)
    return float(np.sqrt(np.mean(diff[ok] ** 2))), float(np.max(np.abs(diff[ok]))), th, diff


def main():
    np.seterr(divide="ignore", invalid="ignore")
    OUT.mkdir(exist_ok=True)
    rows = []
    for particle, src in SOURCES.items():
        for name in RUNS:
            full = src / name
            d = OUT / f"{particle}_{name}"
            d.mkdir(exist_ok=True)
            text = (full / "input.in").read_text()
            assert "max_scattering 200" in text
            (d / "input.in").write_text(text.replace("max_scattering 200", "max_scattering 1"))
            shutil.copy(full / "particle.off", d / "particle.off")
            if not (d / "outputS.out").exists():
                with open(d / "run.log", "w") as log:
                    subprocess.run([str(SIRISMP), "input.in"], cwd=d, stdout=log,
                                   stderr=subprocess.STDOUT, check=True)
            n, k = float(name[1:5]), float(name[-5:])
            rms_all, max_all, th, diff_all = deviation(full, n, k)
            rms_1, max_1, _, diff_1 = deviation(d, n, k)
            rows.append((particle, name, q_sca(full / "details.out"), q_sca(d / "details.out"),
                         rms_all, max_all, rms_1, max_1))
    lines = ["particle,run,Q_sca_all_orders,Q_sca_single_reflection,single_fraction,"
             "rms_dev_all,max_dev_all,rms_dev_single,max_dev_single"]
    print(f"{'particle':10s} {'run':13s} {'Qsca all':>8s} {'single':>7s} {'frac':>5s} "
          f"{'rms(all)':>8s} {'max(all)':>8s} {'rms(1)':>7s} {'max(1)':>7s}")
    for p, nme, qa, q1, ra, ma, r1, m1 in rows:
        print(f"{p:10s} {nme:13s} {qa:8.4f} {q1:7.4f} {q1 / qa:5.2f} {ra:8.4f} {ma:8.4f} {r1:7.4f} {m1:7.4f}")
        lines.append(f"{p},{nme},{qa:.6g},{q1:.6g},{q1 / qa:.4f},{ra:.4g},{ma:.4g},{r1:.4g},{m1:.4g}")
    (OUT / "summary.csv").write_text("\n".join(lines) + "\n")
    print(f"wrote {(OUT / 'summary.csv').relative_to(REPO)}")


if __name__ == "__main__":
    main()
