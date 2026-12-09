"""
Run sirismp for the Γ/ρ shape sweep: every shape in settings.csv × 4 materials.

One folder per shape × material:
    sweeps/gamma_rho/runs/x<size>/<shape>__<material>/
        particle.off   copy of sweeps/gamma_rho/shapes/<shape>/particle.off
        input.in       sirismp input
        run.log        sirismp stdout/stderr
        outputS.out, details.out, ...  sirismp output
        params.json    written LAST: its presence (with matching settings)
                       marks the run as finished, so re-running the script
                       skips finished runs and redoes interrupted ones.

Settings are the materials screen's (screening/run_screening.py): solid
particle, ray seed 12345, wavelength 2π so mesh_scale = size parameter x,
same fixed sirismp numerics. Defaults here: x = 20, 20,000 rays, 5° bins
(36 bins, 37 rows), 4 runs in parallel. Materials run in priority order
(amorphous carbon, iron-rich pyroxene, olivine, water ice) so the first two
finish early; n, k are the red-filter values from screening/materials.csv.

After the runs, results_x<size>.csv lists P_max = max(−S12/S11), its angle,
and Q_abs/Q_sca for every run that has finished.

Usage:
    python3 sweeps/gamma_rho/run_gamma_rho.py                    # all 44 runs at x = 20
    python3 sweeps/gamma_rho/run_gamma_rho.py --list             # status only
    python3 sweeps/gamma_rho/run_gamma_rho.py --x 200 --shapes G07_R080 G20_R080 G50_R080 G07_R010
    python3 sweeps/gamma_rho/run_gamma_rho.py --shapes G07_R080_seed2 G07_R080_seed3 \
        --materials "Iron-rich pyroxene" "Water ice"                # 3-seed yardstick
    python3 sweeps/gamma_rho/run_gamma_rho.py --nrays 500 --out /tmp/calib    # timing calibration
"""

import argparse
import csv
import json
import shutil
import subprocess
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "screening"))
import run_screening as scr  # noqa: E402

SETTINGS = HERE / "settings.csv"
SHAPES = HERE / "shapes"
DEFAULT_OUT = HERE / "runs"

# Priority order: carbon and pyroxene first
MATERIALS = ["Amorphous carbon", "Iron-rich pyroxene", "Olivine", "Water ice"]
NRAYS = 20_000
NBINS = 36
JOBS = 4

RESULT_COLUMNS = ["shape", "series", "gamma_deg", "rho_pct", "material", "n", "k",
                  "size_parameter", "max_pol", "angle_max_pol", "Q_abs", "Q_sca",
                  "runtime_s", "run_dir"]


def shape_name(row):
    name = f"G{int(row['target_gamma_deg']):02d}_R{int(float(row['target_rho_pct'])):03d}"
    return name + (f"_seed{row['seed']}" if int(row["seed"]) != 1 else "")


def read_shapes():
    """Distinct shapes from settings.csv, in file order (Γ series, then ρ series)."""
    shapes = {}
    for row in csv.DictReader(SETTINGS.open()):
        name = shape_name(row)
        if name not in shapes:
            shapes[name] = row
    return shapes


def input_text(mat, nrays, nbins, size):
    f = scr.SIRIS_FIXED
    return "\n".join([
        f"nrays {nrays}",
        f"max_scattering {f['max_scattering']}",
        f"killswitch_start {f['killswitch_start']}",
        f"nbins {nbins}",
        f"I_cutoff_limit {f['I_cutoff_limit']}",
        f"seed {scr.RAY_SEED}",
        f"wavelen {scr.WAVELEN!r}",
        f"mesh_scale {size}",
        "mesh particle.off",
        f"force_interaction {f['force_interaction']}",
        f"beam_radius {f['beam_radius']}",
        f"material1 {mat['n']!r} {mat['k']!r} 0",   # solid: nothing after the 0 is read
    ]) + "\n"


def run_params(shape, row, mat, nrays, nbins, size, mesh_hash):
    return {
        "shape": shape, "gs": {k: row[k] for k in
                               ("sigma", "nu", "lmin", "lmax", "seed", "rows_per_octant")},
        "gamma_deg": float(row["gamma_deg"]), "rho_pct": float(row["rho_pct"]),
        "material": mat["name"], "n": mat["n"], "k": mat["k"],
        "nrays": nrays, "nbins": nbins, "size_parameter": size,
        "wavelen": scr.WAVELEN, "ray_seed": scr.RAY_SEED, "solid": True,
        "mesh_sha256": mesh_hash, "siris_fixed": scr.SIRIS_FIXED,
    }


def is_done(run_dir, params):
    pj = run_dir / "params.json"
    if not pj.exists() or not (run_dir / "outputS.out").exists():
        return False
    old = json.loads(pj.read_text())
    return all(old.get(k) == v for k, v in params.items())


def run_one(job, force, counter):
    run_dir, params, mesh = job["run_dir"], job["params"], job["mesh"]
    label = run_dir.name
    if not force and is_done(run_dir, params):
        return "skipped"
    run_dir.mkdir(parents=True, exist_ok=True)
    (run_dir / "params.json").unlink(missing_ok=True)
    shutil.copy(mesh, run_dir / "particle.off")
    mat = {"n": params["n"], "k": params["k"]}
    (run_dir / "input.in").write_text(
        input_text(mat, params["nrays"], params["nbins"], params["size_parameter"]))
    scr.log(f"start {label}")
    t0 = time.time()
    try:
        with open(run_dir / "run.log", "w") as logf:
            subprocess.run([str(scr.SIRISMP_EXE), "input.in"], cwd=run_dir,
                           stdout=logf, stderr=subprocess.STDOUT, check=True)
        if not (run_dir / "outputS.out").exists():
            raise RuntimeError("no outputS.out (see run.log)")
    except Exception as e:
        scr.log(f"FAILED {label}: {e}")
        return "failed"
    elapsed = time.time() - t0
    (run_dir / "params.json").write_text(
        json.dumps({**params, "runtime_s": round(elapsed, 1)}, indent=2) + "\n")
    with counter["lock"]:
        counter["done"] += 1
        n = counter["done"]
    scr.log(f"done  {label}  {elapsed:.0f} s  [{n}/{counter['total']}]")
    return "ok"


def collect(runs_dir, shapes, out_csv):
    """Table of every finished run in runs_dir (not only this invocation's)."""
    rows = []
    for pj in sorted(runs_dir.glob("*/params.json")):
        run_dir = pj.parent
        p = json.loads(pj.read_text())
        s = scr.summarize_output(run_dir / "outputS.out")
        d = scr.read_details(run_dir / "details.out")
        rows.append({"shape": p["shape"], "series": shapes[p["shape"]]["series"],
                     "gamma_deg": p["gamma_deg"], "rho_pct": p["rho_pct"],
                     "material": p["material"], "n": p["n"], "k": p["k"],
                     "size_parameter": p["size_parameter"],
                     "max_pol": f"{s['max_pol']:.5f}", "angle_max_pol": s["angle_max_pol"],
                     "Q_abs": d.get("Q_abs"), "Q_sca": d.get("Q_sca"),
                     "runtime_s": p.get("runtime_s"), "run_dir": scr.rel(run_dir)})
    with out_csv.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=RESULT_COLUMNS)
        w.writeheader()
        w.writerows(rows)
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--x", type=float, default=20, help="size parameter (mesh_scale)")
    ap.add_argument("--nrays", type=int, default=NRAYS)
    ap.add_argument("--nbins", type=int, default=NBINS)
    ap.add_argument("--jobs", type=int, default=JOBS)
    ap.add_argument("--shapes", nargs="+", help="shape names (default: all in settings.csv)")
    ap.add_argument("--materials", nargs="+", help="material names (default: all 4)")
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--list", action="store_true")
    args = ap.parse_args()

    size = int(args.x) if float(args.x).is_integer() else args.x
    all_mats = {m["name"]: m for m in scr.read_materials(scr.DEFAULT_MATERIALS)}
    mats = [all_mats[m] for m in (args.materials or MATERIALS)]
    shapes = read_shapes()
    # Yardstick shapes (other GS seeds) run only when named with --shapes
    names = args.shapes or [n for n, r in shapes.items() if r["series"] != "yardstick"]
    runs_dir = args.out.resolve() / f"x{size}"

    jobs = []
    for mat in mats:                       # material-major: priority materials first
        for name in names:
            row = shapes[name]
            mesh = SHAPES / name / "particle.off"
            if not mesh.exists():
                sys.exit(f"missing {scr.rel(mesh)}: run render_gamma_rho.py first")
            params = run_params(name, row, mat, args.nrays, args.nbins, size, scr.sha256(mesh))
            jobs.append({"run_dir": runs_dir / f"{name}__{scr.safe_name(mat['name'])}",
                         "params": params, "mesh": mesh, "series": row["series"]})

    todo = [j for j in jobs if args.force or not is_done(j["run_dir"], j["params"])]
    if args.list:
        for j in jobs:
            print(f"{j['run_dir'].name:40s} {'todo' if j in todo else 'done'}")
        print(f"{len(jobs) - len(todo)}/{len(jobs)} done")
        return

    scr.log(f"x = {size}, {args.nrays} rays, {args.nbins} bins, {args.jobs} parallel: "
            f"{len(todo)} to run, {len(jobs) - len(todo)} already done -> {scr.rel(runs_dir)}")
    counter = {"lock": threading.Lock(), "done": 0, "total": len(todo)}
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        status = list(pool.map(lambda j: run_one(j, args.force, counter), todo))
    scr.log(f"finished in {time.time() - t0:.0f} s; {status.count('failed')} failed")

    rows = collect(runs_dir, shapes, args.out.resolve() / f"results_x{size}.csv")
    scr.log(f"results: {len(rows)} finished runs in results_x{size}.csv")


if __name__ == "__main__":
    main()
