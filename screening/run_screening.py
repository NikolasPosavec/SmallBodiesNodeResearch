"""
Materials screening: run sirismp on ONE fixed irregular Gaussian particle for
every material in materials.csv, and summarize the polarization curves.

What it does
------------
1. Builds the particle shape with GS from the SHAPE settings below
   (written to <out>/shape/GS-input.in and <out>/shape/particle.off).
2. For each material, makes <out>/runs/<material>/ with a copy of the mesh,
   an input.in, and runs sirismp there (stdout -> run.log).
3. Writes <out>/screening_results.csv with, per material:
   max(-S12/S11) and its angle, the minimum of -S12/S11 on the backscatter
   side (the negative-polarization branch) and its angle, S11 at 0 and 180 deg,
   plus Q_abs / Q_sca from sirismp's details.out.

Particles are SOLID: the material line is `material1 n k 0`. The trailing 0 is
sirismp's "diffuse inclusions" flag; with it off, sirismp does not read the
mean-free-path / albedo / phase-matrix fields at all, so the particle is a
homogeneous grain with refractive index n + ik.

A run whose params.json exists with the same settings is skipped on re-runs
(params.json is written last, so its presence means the run finished).
Use --force to redo runs.

Usage (from anywhere; all paths are relative to the repo):
    python3 screening/run_screening.py                  # screen all materials
    python3 screening/run_screening.py --list           # show materials and status
    python3 screening/run_screening.py --only olivine   # one material (name or folder name)

Reference screen on Danielle's near-spherical particle, to measure shape effects:
    python3 screening/run_screening.py --shape sigma=0.01 lmin=10 lmax=30 \
        --out screening/sphere_reference

The follow-up production run (900k rays, 1 deg bins) for one chosen material,
kept separate from the screen:
    python3 screening/run_screening.py --only olivine --nrays 900000 --nbins 180 \
        --out screening/final_900k_1deg
"""

import argparse
import csv
import hashlib
import json
import math
import shutil
import subprocess
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np


# ============================================================
# SETTINGS (edit here)
# ============================================================

# --- Particle shape (GS, Gaussian random sphere) ---
SHAPE = {
    "sigma": 0.2,        # relative standard deviation of the radial distance
    "power_law": 4.0,    # power-law index of the correlation (covariance) series
    "lmin": 2,           # minimum degree in the series
    "lmax": 10,          # maximum degree in the series
    "seed": 1,           # GS random seed (positive = reproducible shape)
    "rows_per_octant": 30,  # mesh resolution (triangle rows per octant)
}

# --- sirismp settings ---
NRAYS = 20_000           # rays launched (about 70% miss the particle with beam_radius -1)
NBINS = 36               # 180/36 = 5 deg bins -> 37 output rows (0, 5, ..., 180)
SIZE_PARAMETER = 20      # x = 2*pi*a/lambda; with wavelen = 2*pi this is the mesh scale
WAVELEN = 2 * math.pi
RAY_SEED = 12345         # sirismp ray random seed (same for every material)

# Fixed sirismp numerics, same as Danielle's run_siris_particles.py
SIRIS_FIXED = {
    "max_scattering": 200,
    "killswitch_start": 70,
    "I_cutoff_limit": 0.0000001,
    "force_interaction": 1,
    "beam_radius": -1,
}

# The negative-polarization branch is searched only at angles >= this
NEG_BRANCH_MIN_ANGLE = 90.0

# sirismp is single-threaded; the M4 Air has 4 performance cores
DEFAULT_JOBS = 4

# --- Paths (relative to the repo root) ---
REPO = Path(__file__).resolve().parent.parent
GS_EXE = REPO / "GS" / "GS"
SIRISMP_EXE = REPO / "multi-particle" / "sirismp"
DEFAULT_MATERIALS = REPO / "screening" / "materials.csv"
DEFAULT_OUT = REPO / "screening"

RESULT_COLUMNS = [
    "material", "n", "k",
    "max_pol", "angle_max_pol",
    "min_pol", "angle_min_pol",
    "S11_0", "S11_180",
    "Q_abs", "Q_sca",
    "nrays", "nbins", "source", "run_dir", "status", "error",
]


# ============================================================
# HELPERS
# ============================================================

_print_lock = threading.Lock()


def log(msg):
    with _print_lock:
        print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def rel(path):
    """Path relative to the repo for printing/CSV, absolute if outside it."""
    try:
        return str(Path(path).resolve().relative_to(REPO))
    except ValueError:
        return str(path)


def safe_name(name):
    """Folder name for a material, same convention as Danielle's batch script."""
    return (name.lower().replace(" ", "_").replace("-", "_")
            .replace("(", "").replace(")", ""))


def read_materials(path):
    materials = []
    with open(path, newline="") as f:
        for row in csv.DictReader(f):
            row = {k.strip(): (v or "").strip() for k, v in row.items()}
            if not row.get("name"):
                continue
            materials.append({
                "name": row["name"],
                "n": float(row["n"]),
                "k": float(row["k"]),
                "source": row.get("source", ""),
            })
    return materials


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def gs_input_text(shape):
    # GS skips the first three lines, then reads one value per line.
    return f"""
INPUT FILE for Gaussian spheres (siris4-framework), written by screening/run_screening.py

1               ! Number of Gaussian spheres.
{shape['seed']}               ! Seed for the random number generator. Non-positive number for random seed.
{shape['sigma']}             ! Relative standard deviation of radial distance.
{shape['power_law']}             ! Power law index for correlation. Increase for more regular shape.
{shape['lmin']}               ! Minimum degree in correlation series.
{shape['lmax']}              ! Maximum degree in correlation series.
{shape['rows_per_octant']}              ! Discretization: number of triangle rows per octant.
! Next line, prefix for output files.
particle
0               ! Output in Matlab format. 0 for no, 1 for yes.
0               ! Output for IDL format.
0               ! Output in VTK format
1               ! Output in OFF format
0               ! Output in OBJ format
"""


def make_shape(out_dir, shape):
    """Run GS once; return the path to the particle mesh (.off)."""
    shape_dir = out_dir / "shape"
    shape_dir.mkdir(parents=True, exist_ok=True)
    (shape_dir / "GS-input.in").write_text(gs_input_text(shape))
    with open(shape_dir / "GS.log", "w") as logf:
        subprocess.run([str(GS_EXE), "GS-input.in"], cwd=shape_dir,
                       stdout=logf, stderr=subprocess.STDOUT, check=True)
    mesh = shape_dir / "particle.off"
    if not mesh.exists():
        raise RuntimeError(f"GS did not write {mesh}; see {shape_dir / 'GS.log'}")
    (shape_dir / "shape.json").write_text(json.dumps(
        {**shape, "mesh_sha256": sha256(mesh)}, indent=2) + "\n")
    return mesh


def sirismp_input_text(mat, nrays, nbins, mesh_name):
    lines = [
        f"nrays {nrays}",
        f"max_scattering {SIRIS_FIXED['max_scattering']}",
        f"killswitch_start {SIRIS_FIXED['killswitch_start']}",
        f"nbins {nbins}",
        f"I_cutoff_limit {SIRIS_FIXED['I_cutoff_limit']}",
        f"seed {RAY_SEED}",
        f"wavelen {WAVELEN!r}",
        f"mesh_scale {SIZE_PARAMETER}",
        f"mesh {mesh_name}",
        f"force_interaction {SIRIS_FIXED['force_interaction']}",
        f"beam_radius {SIRIS_FIXED['beam_radius']}",
        # n k diffuse_inclusions(0 = solid, nothing else is read)
        f"material1 {mat['n']!r} {mat['k']!r} 0",
    ]
    return "\n".join(lines) + "\n"


def read_details(path):
    """Q_abs and Q_sca from sirismp's details.out."""
    out = {}
    for line in Path(path).read_text().splitlines():
        for key in ("Q_abs", "Q_sca"):
            if line.startswith(key + " ") or line.startswith(key + ":"):
                out[key] = float(line.split(":", 1)[1])
    return out


def summarize_output(path):
    """Polarization and intensity summary from outputS.out.

    outputS.out: one row per bin centre (0, dtheta, ..., 180 deg; nbins+1 rows).
    Column 0 = scattering angle in degrees, columns 1..16 = S11 S12 ... S44.
    """
    d = np.loadtxt(path)
    theta, s11, s12 = d[:, 0], d[:, 1], d[:, 2]
    with np.errstate(divide="ignore", invalid="ignore"):
        pol = -s12 / s11
    # The 0 and 180 deg rows are half-width bins (fewest rays, and the degree of
    # polarization is zero there by symmetry), so extremes are searched inside.
    inside = (theta > 0) & (theta < 180) & np.isfinite(pol)
    back = inside & (theta >= NEG_BRANCH_MIN_ANGLE)
    i_max = np.flatnonzero(inside)[np.argmax(pol[inside])]
    i_min = np.flatnonzero(back)[np.argmin(pol[back])]
    return {
        "max_pol": pol[i_max], "angle_max_pol": theta[i_max],
        "min_pol": pol[i_min], "angle_min_pol": theta[i_min],
        "S11_0": s11[0], "S11_180": s11[-1],
        "rows": len(theta),
    }


def run_params(mat, nrays, nbins, shape, mesh_hash):
    return {
        "material": mat["name"], "n": mat["n"], "k": mat["k"], "source": mat["source"],
        "nrays": nrays, "nbins": nbins, "size_parameter": SIZE_PARAMETER,
        "wavelen": WAVELEN, "ray_seed": RAY_SEED, "solid": True,
        "shape": shape, "mesh_sha256": mesh_hash, "siris_fixed": SIRIS_FIXED,
    }


def is_done(run_dir, params):
    pj = run_dir / "params.json"
    if not pj.exists() or not (run_dir / "outputS.out").exists():
        return False
    old = json.loads(pj.read_text())
    # "source" is bookkeeping only; changing it must not trigger a rerun
    return all(old.get(k) == v for k, v in params.items() if k != "source")


def run_one(mat, mesh, runs_dir, nrays, nbins, shape, mesh_hash, force, counter):
    folder = safe_name(mat["name"])
    run_dir = runs_dir / folder
    result = {"material": mat["name"], "n": mat["n"], "k": mat["k"],
              "source": mat["source"], "nrays": nrays, "nbins": nbins,
              "run_dir": rel(run_dir), "status": "", "error": ""}
    params = run_params(mat, nrays, nbins, shape, mesh_hash)
    try:
        if not force and is_done(run_dir, params):
            log(f"skip  {mat['name']} (already done with these settings)")
            result["status"] = "skipped_done"
        else:
            run_dir.mkdir(parents=True, exist_ok=True)
            (run_dir / "params.json").unlink(missing_ok=True)
            shutil.copy(mesh, run_dir / "particle.off")
            (run_dir / "input.in").write_text(
                sirismp_input_text(mat, nrays, nbins, "particle.off"))
            log(f"start {mat['name']}  (n={mat['n']}, k={mat['k']})")
            t0 = time.time()
            with open(run_dir / "run.log", "w") as logf:
                subprocess.run([str(SIRISMP_EXE), "input.in"], cwd=run_dir,
                               stdout=logf, stderr=subprocess.STDOUT, check=True)
            elapsed = time.time() - t0
            if not (run_dir / "outputS.out").exists():
                raise RuntimeError("sirismp finished but wrote no outputS.out (see run.log)")
            (run_dir / "params.json").write_text(json.dumps(
                {**params, "runtime_s": round(elapsed, 1)}, indent=2) + "\n")
            result["status"] = "ok"
            with counter["lock"]:
                counter["done"] += 1
                done = counter["done"]
            log(f"done  {mat['name']}  {elapsed:.0f} s  [{done}/{counter['total']} new runs]")

        summary = summarize_output(run_dir / "outputS.out")
        if summary.pop("rows") != nbins + 1:
            raise RuntimeError(f"expected {nbins + 1} rows in outputS.out")
        result.update(summary)
        result.update(read_details(run_dir / "details.out"))
    except Exception as e:  # log and keep going with the other materials
        result["status"] = "failed"
        result["error"] = f"{type(e).__name__}: {e}"
        log(f"FAILED {mat['name']}: {result['error']}")
    return result


def write_results(path, results):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=RESULT_COLUMNS, extrasaction="ignore")
        w.writeheader()
        for r in results:
            w.writerow({k: (f"{v:.6g}" if isinstance(v, (float, np.floating)) else v)
                        for k, v in r.items()})


# ============================================================
# MAIN
# ============================================================

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--materials", type=Path, default=DEFAULT_MATERIALS,
                    help="CSV with columns name,n,k,source (default: screening/materials.csv)")
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT,
                    help="output folder; runs go to <out>/runs/<material>/ (default: screening/)")
    ap.add_argument("--nrays", type=int, default=NRAYS)
    ap.add_argument("--nbins", type=int, default=NBINS)
    ap.add_argument("--jobs", type=int, default=DEFAULT_JOBS, help="parallel sirismp runs")
    ap.add_argument("--only", nargs="+", metavar="NAME",
                    help="run only these materials (name or folder name, case-insensitive)")
    ap.add_argument("--force", action="store_true", help="redo runs that are already done")
    ap.add_argument("--shape", nargs="+", metavar="KEY=VALUE", default=[],
                    help="override SHAPE settings, e.g. --shape sigma=0.01 lmin=10 lmax=30")
    ap.add_argument("--list", action="store_true", help="list materials and status, then exit")
    args = ap.parse_args()

    out_dir = args.out if args.out.is_absolute() else (Path.cwd() / args.out)
    out_dir = out_dir.resolve()
    runs_dir = out_dir / "runs"
    materials = read_materials(args.materials)

    if args.only:
        wanted = {w.lower() for w in args.only}
        materials = [m for m in materials
                     if m["name"].lower() in wanted or safe_name(m["name"]) in wanted]
        if not materials:
            sys.exit(f"No material matches {args.only}")

    if args.list:
        for m in materials:
            pj = runs_dir / safe_name(m["name"]) / "params.json"
            status = "done" if pj.exists() else "not run"
            print(f"{m['name']:35s} n={m['n']:<7g} k={m['k']:<10g} {status}")
        return

    for exe in (GS_EXE, SIRISMP_EXE):
        if not exe.exists():
            sys.exit(f"Missing {exe.relative_to(REPO)}; build it first (make GS multiparticle)")

    shape = dict(SHAPE)
    for item in args.shape:
        key, _, value = item.partition("=")
        if key not in SHAPE or not value:
            sys.exit(f"--shape: expected KEY=VALUE with KEY in {list(SHAPE)}, got {item!r}")
        shape[key] = type(SHAPE[key])(value)

    log(f"shape: {shape}")
    mesh = make_shape(out_dir, shape)
    mesh_hash = sha256(mesh)
    log(f"mesh:  {rel(mesh)}  sha256 {mesh_hash[:12]}")
    log(f"{len(materials)} materials, {args.nrays} rays, {args.nbins} bins "
        f"({180 / args.nbins:g} deg), x = {SIZE_PARAMETER}, {args.jobs} parallel jobs")

    counter = {"lock": threading.Lock(), "done": 0, "total": len(materials)}
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        results = list(pool.map(
            lambda m: run_one(m, mesh, runs_dir, args.nrays, args.nbins,
                              shape, mesh_hash, args.force, counter),
            materials))

    results_path = out_dir / "screening_results.csv"
    write_results(results_path, results)
    n_failed = sum(r["status"] == "failed" for r in results)
    log(f"finished in {time.time() - t0:.0f} s; {n_failed} failed")
    log(f"results: {rel(results_path)}")

    print(f"\n{'material':35s} {'max pol':>8s} {'@deg':>5s} {'min pol':>8s} {'@deg':>5s}")
    for r in results:
        if r["status"] == "failed":
            print(f"{r['material']:35s} FAILED: {r['error']}")
        else:
            print(f"{r['material']:35s} {r['max_pol']:8.3f} {r['angle_max_pol']:5.0f} "
                  f"{r['min_pol']:8.3f} {r['angle_min_pol']:5.0f}")


if __name__ == "__main__":
    main()
