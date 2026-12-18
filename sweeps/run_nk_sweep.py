"""
Refractive-index sweep (n x k grid) on the materials-screening particle.

Same calculation as the Nov 19 materials screen (screening/run_screening.py),
but over a grid of refractive indices m = n + ik instead of named materials:
    n = 1.3, 1.4, ..., 1.9   (the 0.3-step reading 1.3 / 1.6 / 1.9 is a subset)
    k = 0, 0.05, 0.5
-> 21 runs, one folder each: sweeps/nk/n1.30_k0.000/ etc.

Everything except n and k is taken from the screen, so the only thing that
changes between runs is the refractive index:
  - mesh: screening/shape/particle.off, reused as-is (not regenerated); its
    sha256 is checked against screening/shape/shape.json
  - sirismp input lines and fixed numerics: imported from screening/run_screening.py
    (20,000 rays, 36 bins = 5 deg, x = 20, ray seed 12345, solid particle
    `material1 n k 0`, i.e. no diffuse inclusions)

Each run folder gets input.in, a copy of the mesh, sirismp's outputs, run.log,
and params.json (n, k, all settings, runtime, git commit, timestamp).
params.json is written last, so a folder with params.json + outputS.out is
finished and is skipped on re-runs (restartable).

Usage (from anywhere):
    python3 sweeps/run_nk_sweep.py --list              # grid and status
    python3 sweeps/run_nk_sweep.py --point 1.6 0.05    # one grid point (sanity check)
    python3 sweeps/run_nk_sweep.py                     # everything not yet done
    python3 sweeps/run_nk_sweep.py --check-olivine     # rerun the screen's olivine and
                                                       # compare with screening/runs/olivine
"""

import argparse
import hashlib
import json
import shutil
import subprocess
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / "screening"))
import run_screening as scr  # noqa: E402  (screen settings: single source of truth)


# ============================================================
# SETTINGS
# ============================================================

N_VALUES = [round(1.3 + 0.1 * i, 2) for i in range(7)]   # 1.3 ... 1.9
K_VALUES = [0.0, 0.05, 0.5]
K_ZERO = 0.0          # value actually passed to sirismp for k = 0 (see --k-zero)

NRAYS = scr.NRAYS     # 20,000
NBINS = scr.NBINS     # 36 -> 5 deg bins, 37 output rows

SCREEN_DIR = REPO / "screening"
MESH = SCREEN_DIR / "shape" / "particle.off"
SHAPE_JSON = SCREEN_DIR / "shape" / "shape.json"
OLIVINE_REF = SCREEN_DIR / "runs" / "olivine"

OUT_DIR = REPO / "sweeps" / "nk"
CHECK_DIR = OUT_DIR / "check_olivine"

DEFAULT_JOBS = 4      # sirismp is single-threaded; M4 Air has 4 performance cores


# ============================================================
# HELPERS
# ============================================================

_print_lock = threading.Lock()


def log(msg):
    with _print_lock:
        print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def run_name(n, k):
    return f"n{n:.2f}_k{k:.3f}"


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def git_commit():
    try:
        out = subprocess.run(["git", "rev-parse", "HEAD"], cwd=REPO,
                             capture_output=True, text=True, check=True).stdout.strip()
        dirty = subprocess.run(["git", "status", "--porcelain"], cwd=REPO,
                               capture_output=True, text=True).stdout.strip()
        return out + ("-dirty" if dirty else "")
    except Exception:
        return "unknown"


def check_mesh():
    """The mesh must be the screen's, byte for byte."""
    expected = json.loads(SHAPE_JSON.read_text())
    got = sha256(MESH)
    if got != expected["mesh_sha256"]:
        sys.exit(f"{MESH} sha256 {got[:12]} != screen's {expected['mesh_sha256'][:12]}")
    shape = {k: v for k, v in expected.items() if k != "mesh_sha256"}
    return shape, got


def check_output(path, nbins):
    """outputS.out must have nbins+1 rows and finite, positive-sum S11."""
    d = np.loadtxt(path)
    if d.shape[0] != nbins + 1:
        raise RuntimeError(f"{path}: {d.shape[0]} rows, expected {nbins + 1}")
    s11 = d[:, 1]
    if not np.all(np.isfinite(s11)):
        raise RuntimeError(f"{path}: non-finite S11")
    if not np.all(np.isfinite(d[1:-1, 2] / s11[1:-1])):
        raise RuntimeError(f"{path}: non-finite -S12/S11 inside 0-180")
    return d


def is_done(run_dir):
    return (run_dir / "params.json").exists() and (run_dir / "outputS.out").exists()


def run_one(run_dir, n, k_nominal, k_used, label, shape, mesh_hash, commit, counter,
            mesh=MESH, nrays=NRAYS, extra=None):
    """One sirismp run. mesh / nrays default to the Dec 3 screening sweep; other
    sweeps (e.g. sweeps/nk_g7r100/run_g7r100.py) pass their own. extra: dict of
    additional params.json fields."""
    if is_done(run_dir):
        log(f"skip  {run_dir.name} (already done)")
        return "skipped"
    run_dir.mkdir(parents=True, exist_ok=True)
    (run_dir / "params.json").unlink(missing_ok=True)
    shutil.copy(mesh, run_dir / "particle.off")
    mat = {"name": label, "n": n, "k": k_used}
    (run_dir / "input.in").write_text(
        scr.sirismp_input_text(mat, nrays, NBINS, "particle.off"))

    log(f"start {run_dir.name}  (n={n}, k={k_used!r})")
    t0 = time.time()
    started = datetime.now().astimezone().isoformat(timespec="seconds")
    with open(run_dir / "run.log", "w") as logf:
        subprocess.run([str(scr.SIRISMP_EXE), "input.in"], cwd=run_dir,
                       stdout=logf, stderr=subprocess.STDOUT, check=True)
    elapsed = time.time() - t0
    check_output(run_dir / "outputS.out", NBINS)

    params = {
        "run": run_dir.name, "label": label,
        "n": n, "k": k_nominal, "k_sirismp": k_used,
        "nrays": nrays, "nbins": NBINS, "bin_width_deg": 180 / NBINS,
        "size_parameter": scr.SIZE_PARAMETER, "wavelen": scr.WAVELEN,
        "mesh_scale": scr.SIZE_PARAMETER, "ray_seed": scr.RAY_SEED,
        "solid": True, "material_line": f"material1 {n!r} {k_used!r} 0",
        "shape": shape, "mesh": scr.rel(mesh), "mesh_sha256": mesh_hash,
        "siris_fixed": scr.SIRIS_FIXED,
        "runtime_s": round(elapsed, 1), "started": started,
        "git_commit": commit, "host": "MacBook Air M4",
    }
    params.update(extra or {})
    (run_dir / "params.json").write_text(json.dumps(params, indent=2) + "\n")
    with counter["lock"]:
        counter["done"] += 1
        done = counter["done"]
    log(f"done  {run_dir.name}  {elapsed:.0f} s  [{done}/{counter['total']}]")
    return "ok"


def grid(k_zero):
    for k in K_VALUES:
        for n in N_VALUES:
            yield n, k, (k_zero if k == 0 else k)


# ============================================================
# MAIN
# ============================================================

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--list", action="store_true", help="show the grid and status, then exit")
    ap.add_argument("--point", nargs=2, type=float, metavar=("N", "K"),
                    help="run only this grid point")
    ap.add_argument("--jobs", type=int, default=DEFAULT_JOBS, help="parallel sirismp runs")
    ap.add_argument("--k-zero", type=float, default=K_ZERO,
                    help="value passed to sirismp for k = 0 (default 0; e.g. 1e-8 if 0 misbehaves)")
    ap.add_argument("--check-olivine", action="store_true",
                    help="rerun the screen's olivine (n 1.743, k 0.066) into "
                         "sweeps/nk/check_olivine and compare with screening/runs/olivine")
    args = ap.parse_args()

    points = list(grid(args.k_zero))
    if args.point:
        n, k = round(args.point[0], 2), args.point[1]
        points = [p for p in points if p[0] == n and p[1] == k]
        if not points:
            sys.exit(f"({n}, {k}) is not on the grid n={N_VALUES}, k={K_VALUES}")

    if args.list:
        for n, k, k_used in points:
            d = OUT_DIR / run_name(n, k)
            status = "done" if is_done(d) else "not run"
            print(f"{d.name:16s} n={n:<5g} k={k:<5g} (sirismp k={k_used!r:7s}) {status}")
        return

    if not scr.SIRISMP_EXE.exists():
        sys.exit("Missing multi-particle/sirismp; build it first (make multiparticle)")
    shape, mesh_hash = check_mesh()
    commit = git_commit()
    log(f"mesh {scr.rel(MESH)} sha256 {mesh_hash[:12]} (matches screen)  commit {commit[:12]}")

    if args.check_olivine:
        counter = {"lock": threading.Lock(), "done": 0, "total": 1}
        run_one(CHECK_DIR, 1.743, 0.066, 0.066, "Olivine", shape, mesh_hash, commit, counter)
        same_input = (CHECK_DIR / "input.in").read_text() == (OLIVINE_REF / "input.in").read_text()
        a, b = np.loadtxt(CHECK_DIR / "outputS.out"), np.loadtxt(OLIVINE_REF / "outputS.out")
        identical = (CHECK_DIR / "outputS.out").read_bytes() == (OLIVINE_REF / "outputS.out").read_bytes()
        print(f"input.in identical to screen:   {same_input}")
        print(f"outputS.out byte-identical:     {identical}")
        print(f"max |difference| in any column: {np.max(np.abs(a - b)):.3g}")
        sys.exit(0 if identical else 1)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    todo = [p for p in points if not is_done(OUT_DIR / run_name(p[0], p[1]))]
    log(f"{len(points)} grid points, {len(todo)} to run, {NRAYS} rays, {NBINS} bins, "
        f"{args.jobs} parallel jobs, k=0 passed as {args.k_zero!r}")
    counter = {"lock": threading.Lock(), "done": 0, "total": len(todo)}
    t0 = time.time()

    def job(p):
        n, k, k_used = p
        try:
            return run_one(OUT_DIR / run_name(n, k), n, k, k_used,
                           f"grid n={n} k={k}", shape, mesh_hash, commit, counter)
        except Exception as e:
            log(f"FAILED {run_name(n, k)}: {type(e).__name__}: {e}")
            return "failed"

    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        statuses = list(pool.map(job, points))
    log(f"finished in {time.time() - t0:.0f} s; "
        f"{statuses.count('ok')} run, {statuses.count('skipped')} skipped, "
        f"{statuses.count('failed')} failed")
    if "failed" in statuses:
        sys.exit(1)


if __name__ == "__main__":
    main()
