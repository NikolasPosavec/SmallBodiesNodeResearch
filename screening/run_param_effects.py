"""
Parameter-effect runs: how each Gaussian-shape parameter changes the scattering.

Starts from the screening particle (sigma 0.2, nu 4, degrees 2-10, seed 1) and
changes one shape parameter at a time, for one material. Also runs a few seeds
(other realizations with the same statistics) to show the grain-to-grain spread,
and the GS approximation of the Ito, Kolokolova et al. (2022) best-fit particle.

Each case is a normal run_screening.py run with --shape overrides, written to
screening/param_effects/<case>/. Finished cases are skipped on re-runs.

Usage:
    python3 screening/run_param_effects.py                 # all cases
    python3 screening/run_param_effects.py --list          # list cases
    python3 docs/plot_param_effects.py                     # figures in docs/img/
"""

import argparse
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
SCREEN = REPO / "screening" / "run_screening.py"
OUT = REPO / "screening" / "param_effects"

# ---- configuration ---------------------------------------------------------
MATERIAL = "Iron-rich pyroxene"   # shape-sensitive (see shape_effect.csv)
NRAYS = 100_000                   # pol noise ~0.007 at 5 deg bins
JOBS = 4

# case name -> overrides of run_screening.SHAPE (baseline: sigma 0.2, nu 4, l 2-10, seed 1)
CASES = {
    "baseline":    {},
    "sigma_0.01":  {"sigma": 0.01},
    "sigma_0.1":   {"sigma": 0.1},
    "sigma_0.3":   {"sigma": 0.3},
    "nu_1":        {"power_law": 1.0},
    "nu_2":        {"power_law": 2.0},
    "nu_6":        {"power_law": 6.0},
    "lmin_1":      {"lmin": 1},
    "lmin_4":      {"lmin": 4},
    "lmax_5":      {"lmax": 5},
    "lmax_20":     {"lmax": 20, "rows_per_octant": 40},
    "seed_2":      {"seed": 2},
    "seed_3":      {"seed": 3},
    "seed_4":      {"seed": 4},
    "paper_bestfit": {"sigma": 0.125, "power_law": 0.5, "lmax": 20, "rows_per_octant": 40},
}
# ----------------------------------------------------------------------------


def rel(p):
    try:
        return Path(p).resolve().relative_to(REPO)
    except ValueError:
        return p


def run_case(name, overrides, nrays):
    out = OUT / name
    cmd = [sys.executable, str(SCREEN), "--only", MATERIAL, "--nrays", str(nrays),
           "--jobs", "1", "--out", str(out)]
    if overrides:
        cmd += ["--shape"] + [f"{k}={v}" for k, v in overrides.items()]
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    with open(out / "run_param_effects.log", "w") as log:
        proc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT)
    status = "ok" if proc.returncode == 0 else f"FAILED (exit {proc.returncode})"
    print(f"{name:15s} {status:10s} {time.time() - t0:5.0f} s  -> {rel(out)}", flush=True)
    return name, proc.returncode


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--nrays", type=int, default=NRAYS)
    ap.add_argument("--jobs", type=int, default=JOBS)
    ap.add_argument("--only", nargs="+", metavar="CASE", help="run only these cases")
    ap.add_argument("--list", action="store_true")
    args = ap.parse_args()

    cases = {k: v for k, v in CASES.items() if not args.only or k in args.only}
    if args.list:
        for k, v in cases.items():
            print(f"{k:15s} {v or '(screening particle)'}")
        return
    print(f"{len(cases)} cases, {MATERIAL}, {args.nrays:,} rays, {args.jobs} parallel", flush=True)
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        results = list(pool.map(lambda kv: run_case(kv[0], kv[1], args.nrays), cases.items()))
    failed = [n for n, rc in results if rc]
    print(f"finished in {time.time() - t0:.0f} s; {len(failed)} failed {failed or ''}")


if __name__ == "__main__":
    main()
