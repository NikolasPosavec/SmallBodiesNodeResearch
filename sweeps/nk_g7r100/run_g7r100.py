"""
n x k sweep on the Γ 7°, ρ 100% particle (Dec 10 meeting request).

Same calculation as the Dec 3 sweep (sweeps/run_nk_sweep.py, whose run_one()
does every run here), with only the mesh changed: sweeps/gamma_rho/shapes/
G07_R100/particle.off (σ 0.153, ν 0.372, degrees 2-20, GS seed 1), checked
against the sha256 in sweeps/nk_g7r100/particle.json (written by
check_particle.py). Solid, x = 20, 5° bins, ray seed 12345, all sirismp
settings from screening/run_screening.py, as on Dec 3.

Job sets (--sets, default: all three real ones):
  grid20k  n = 1.3..1.9 (0.1) x k = 0, 0.05, 0.5 at 20,000 rays  -> runs/rays20k/<run>
  k0_200k  the 7 k = 0 points at 200,000 rays                       -> runs/rays200k/<run>
  check    Dec 3 point n 1.6, k 0.05 rerun on the OLD (screening) particle
           -> check_dec3/n1.60_k0.050, compared byte for byte with sweeps/nk/
  calib    timing calibration: all 21 grid points at --calib-rays rays into
           --calib-out (scratch); writes timing_calibration.csv and prints the
           projected wall time of grid20k + k0_200k on --jobs cores.

Jobs run longest-first (estimates from timing_calibration.csv when present),
so the 200k runs start early and the short ones fill in. Restartable: a run
folder with params.json + outputS.out is skipped.

Usage:
    python3 sweeps/nk_g7r100/run_g7r100.py --list
    python3 sweeps/nk_g7r100/run_g7r100.py --sets calib --calib-out /path/to/scratch
    python3 sweeps/nk_g7r100/run_g7r100.py --sets check
    python3 sweeps/nk_g7r100/run_g7r100.py                     # grid20k + k0_200k + check
"""

import argparse
import csv
import json
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "sweeps"))
import run_nk_sweep as nk  # noqa: E402  (Dec 3 script: grid, run_one, settings)

PARTICLE_JSON = HERE / "particle.json"
RUNS = HERE / "runs"
CHECK_DIR = HERE / "check_dec3"
CALIB_CSV = HERE / "timing_calibration.csv"

RAYS = {"grid20k": 20_000, "k0_200k": 200_000, "check": 20_000}
CHECK_POINT = (1.6, 0.05)
HEAT_MARGIN = 1.3   # fanless M4 Air: 4 parallel runs were 22-58% slower than solo (Nov 10)


def particle():
    info = json.loads(PARTICLE_JSON.read_text())
    mesh = REPO / info["mesh"]
    if not mesh.exists():
        sys.exit(f"{mesh} missing: run sweeps/nk_g7r100/check_particle.py (rebuilds it with GS)")
    got = nk.sha256(mesh)
    if got != info["mesh_sha256"]:
        sys.exit(f"{mesh} sha256 {got[:12]} != particle.json {info['mesh_sha256'][:12]}")
    shape = {k: info[k] for k in ("sigma", "power_law", "lmin", "lmax", "seed", "rows_per_octant")}
    shape.update(name=info["shape_name"], gamma_deg=info["gamma_deg"], rho_pct=info["rho_pct"])
    return mesh, shape, got


def jobs_for(sets, calib_rays=None, calib_out=None):
    """List of dicts: set, run_dir, n, k, k_used, nrays, particle ('g7r100'/'screening')."""
    jobs = []
    for n, k, k_used in nk.grid(nk.K_ZERO):
        name = nk.run_name(n, k)
        if "grid20k" in sets:
            jobs.append(dict(set="grid20k", run_dir=RUNS / "rays20k" / name, n=n, k=k,
                             k_used=k_used, nrays=RAYS["grid20k"], particle="g7r100"))
        if "k0_200k" in sets and k == 0:
            jobs.append(dict(set="k0_200k", run_dir=RUNS / "rays200k" / name, n=n, k=k,
                             k_used=k_used, nrays=RAYS["k0_200k"], particle="g7r100"))
        if "calib" in sets:
            jobs.append(dict(set="calib", run_dir=Path(calib_out) / name, n=n, k=k,
                             k_used=k_used, nrays=calib_rays, particle="g7r100"))
    if "check" in sets:
        n, k = CHECK_POINT
        jobs.append(dict(set="check", run_dir=CHECK_DIR / nk.run_name(n, k), n=n, k=k,
                         k_used=k, nrays=RAYS["check"], particle="screening"))
    return jobs


def load_calibration():
    """{run name: seconds per ray} from timing_calibration.csv, or {}."""
    if not CALIB_CSV.exists():
        return {}
    return {r["run"]: float(r["runtime_s"]) / int(r["nrays"]) for r in csv.DictReader(CALIB_CSV.open())}


def estimate(job, per_ray):
    """Estimated seconds for a job (screening particle: Dec 3 runtime)."""
    name = job["run_dir"].name
    if job["particle"] == "screening":
        return json.loads((nk.OUT_DIR / name / "params.json").read_text())["runtime_s"]
    return per_ray.get(name, 0.0) * job["nrays"]


def lpt_wall_time(durations, workers):
    """Wall time of a longest-first schedule on `workers` parallel slots."""
    slots = [0.0] * workers
    for d in sorted(durations, reverse=True):
        i = slots.index(min(slots))
        slots[i] += d
    return max(slots)


def print_projection(per_ray, workers):
    rows = []
    for s in ("grid20k", "k0_200k"):
        for j in jobs_for([s]):
            rows.append((s, j["run_dir"].name, estimate(j, per_ray)))
    print(f"\n{'set':8s} {'run':14s} {'est. s':>8s}")
    for s, name, t in rows:
        print(f"{s:8s} {name:14s} {t:8.0f}")
    for label, sel in (("grid20k", ["grid20k"]), ("k0_200k", ["k0_200k"]),
                       ("both", ["grid20k", "k0_200k"])):
        d = [t for s, _, t in rows if s in sel]
        wall = lpt_wall_time(d, workers)
        print(f"{label:8s}: CPU {sum(d) / 3600:5.2f} h   wall on {workers} cores "
              f"{wall / 3600:5.2f} h   with x{HEAT_MARGIN} heat margin {wall * HEAT_MARGIN / 3600:5.2f} h")


def compare_check(job):
    ref = nk.OUT_DIR / job["run_dir"].name
    a, b = job["run_dir"], ref
    same_in = (a / "input.in").read_text() == (b / "input.in").read_text()
    same_out = (a / "outputS.out").read_bytes() == (b / "outputS.out").read_bytes()
    same_det = (a / "details.out").read_bytes() == (b / "details.out").read_bytes()
    print(f"check vs Dec 3 {b.relative_to(REPO)}: input.in identical {same_in}, "
          f"outputS.out byte-identical {same_out}, details.out byte-identical {same_det}")
    (a / "comparison.txt").write_text(
        f"Rerun of Dec 3 point {a.name} on the screening particle through "
        f"sweeps/run_nk_sweep.py run_one(), compared with {b.relative_to(REPO)}\n"
        f"input.in identical:            {same_in}\n"
        f"outputS.out byte-identical:    {same_out}\n"
        f"details.out byte-identical:    {same_det}\n")
    return same_in and same_out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sets", nargs="+", default=["grid20k", "k0_200k", "check"],
                    choices=["grid20k", "k0_200k", "check", "calib"])
    ap.add_argument("--jobs", type=int, default=nk.DEFAULT_JOBS)
    ap.add_argument("--list", action="store_true", help="status and runtime projection, then exit")
    ap.add_argument("--calib-rays", type=int, default=2000)
    ap.add_argument("--calib-out", help="scratch folder for the calibration runs")
    args = ap.parse_args()
    if "calib" in args.sets and not args.calib_out:
        sys.exit("--sets calib needs --calib-out")

    mesh, shape, mesh_hash = particle()
    per_ray = load_calibration()
    jobs = jobs_for(args.sets, args.calib_rays, args.calib_out)

    if args.list:
        for j in jobs:
            print(f"{j['set']:8s} {str(j['run_dir'].relative_to(REPO)):48s} "
                  f"{'done' if nk.is_done(j['run_dir']) else 'not run'}")
        if per_ray:
            print_projection(per_ray, args.jobs)
        return

    s_shape, s_hash = nk.check_mesh()   # screening mesh, for the check run
    commit = nk.git_commit()
    todo = [j for j in jobs if not nk.is_done(j["run_dir"])]
    todo.sort(key=lambda j: estimate(j, per_ray), reverse=True)
    nk.log(f"mesh {mesh.relative_to(REPO)} sha256 {mesh_hash[:12]} (matches particle.json); "
           f"commit {commit[:12]}; {len(todo)} of {len(jobs)} runs to do, {args.jobs} parallel")
    counter = {"lock": threading.Lock(), "done": 0, "total": len(todo)}
    t0 = time.time()

    def work(j):
        if j["particle"] == "screening":
            m, sh, h = nk.MESH, s_shape, s_hash
        else:
            m, sh, h = mesh, shape, mesh_hash
        extra = {"sweep": "nk_g7r100", "job_set": j["set"],
                 "particle": "screening (Dec 3)" if j["particle"] == "screening"
                 else "Γ 7°, ρ 100% (G07_R100)"}
        try:
            return nk.run_one(j["run_dir"], j["n"], j["k"], j["k_used"],
                              f"grid n={j['n']} k={j['k']}", sh, h, commit, counter,
                              mesh=m, nrays=j["nrays"], extra=extra)
        except Exception as e:
            nk.log(f"FAILED {j['run_dir']}: {type(e).__name__}: {e}")
            return "failed"

    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        statuses = list(pool.map(work, todo))
    nk.log(f"finished in {time.time() - t0:.0f} s; {statuses.count('ok')} run, "
           f"{statuses.count('failed')} failed")

    if "calib" in args.sets:
        rows = []
        for j in jobs:
            if j["set"] == "calib" and nk.is_done(j["run_dir"]):
                p = json.loads((j["run_dir"] / "params.json").read_text())
                rows.append({"run": j["run_dir"].name, "n": j["n"], "k": j["k"],
                             "nrays": j["nrays"], "runtime_s": p["runtime_s"],
                             "parallel_jobs": args.jobs})
        with open(CALIB_CSV, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        print(f"wrote {CALIB_CSV.relative_to(REPO)}")
        print_projection(load_calibration(), args.jobs)

    ok = "failed" not in statuses
    for j in jobs:
        if j["set"] == "check" and nk.is_done(j["run_dir"]):
            ok = compare_check(j) and ok
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
