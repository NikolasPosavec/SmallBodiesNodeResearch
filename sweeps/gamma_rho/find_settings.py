"""
Find GS settings that hit the correlation angle Γ and roughness ratio ρ targets
of Ito, Kolokolova et al. (2022), for the shape sweep in her parameters.

Targets
  Γ series at ρ = 80%:  Γ = 7, 10, 15, 20, 30, 50 deg
  ρ series at Γ = 7°:   ρ = 10, 20, 40, 60, 80, 100 %
  yardstick:            Γ = 7°, ρ = 80% with GS seeds 2 and 3 (seed 1 is above)

Method (uses the Γ and ρ definitions from docs/render_particles.py, commit 3245e115)
  1. Γ depends only on the covariance (ν, l_min, l_max), not on σ or the seed.
     Degrees l_min = 2 .. l_max = 20 for every Γ up to 30°; with l_min = 2 Γ
     cannot exceed 33.6°, so Γ = 50° uses l_min = 1 .. 20. ν is solved
     (bisection) so that Γ equals the target, then rounded to 3 decimals.
  2. ρ = (max R − min R) / mean R is measured on the GS mesh (seed 1,
     40 rows per octant, fine enough for degree 20).
     R is measured from the origin, as in the paper's Eq. (7). For a fixed seed GS draws the same random field and
     only scales it, so ρ grows monotonically with σ; σ is bisected to hit the
     target ρ, then rounded to 3 decimals and the mesh is rebuilt to report the
     ρ actually obtained.
  3. ρ is also reported from the mesh's volume centroid. With l_min = 1
     (Γ = 50°) much of the variance goes into degree 1, which mostly shifts
     the particle off the origin: centroid ρ is 38% where origin ρ is 80%.
     A variant tuned on centroid ρ was tried (Dec 8) and dropped: centroid ρ
     levels off at 77% (σ 0.875, origin ρ 345%). The sweep uses origin ρ,
     the paper's Eq. (7). Pass about="centroid" to solve_sigma to tune on it.

Writes sweeps/gamma_rho/settings.csv (one row per target) and prints a table.

Usage:
    python3 sweeps/gamma_rho/find_settings.py
"""

import csv
import sys
import tempfile
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "docs"))
from render_particles import correlation_angle, make_mesh, roughness_ratio  # noqa: E402

OUT_CSV = Path(__file__).resolve().parent / "settings.csv"

SEED = 1
ROWS_PER_OCTANT = 40
LMAX = 20
GAMMA_TOL = 2.0   # deg
RHO_TOL = 5.0     # percentage points

# (series, target Γ, target ρ, ρ measured from "origin" or "centroid"[, GS seed])
# "yardstick": the Γ 7°, ρ 80% particle redrawn with other GS seeds (σ re-tuned
# so each also has ρ ≈ 80%), to measure how much a different particle with the
# same statistics changes the scattering.
TARGETS = ([("gamma", g, 80.0, "origin") for g in (7, 10, 15, 20, 30, 50)]
           + [("rho", 7, r, "origin") for r in (10.0, 20.0, 40.0, 60.0, 80.0, 100.0)]
           + [("yardstick", 7, 80.0, "origin", s) for s in (2, 3)])


def lmin_for(gamma):
    return 1 if gamma > 33 else 2


def solve_nu(gamma, lmin, lmax=LMAX):
    """ν with correlation_angle == gamma; Γ increases with ν."""
    def g(nu):
        return correlation_angle({"power_law": nu, "lmin": lmin, "lmax": lmax})
    lo, hi = 0.0, 20.0
    if not g(lo) <= gamma <= g(hi):
        raise ValueError(f"Γ = {gamma}° not reachable with degrees {lmin}-{lmax} "
                         f"(range {g(lo):.1f}-{g(hi):.1f}°)")
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if g(mid) < gamma else (lo, mid)
    return round((lo + hi) / 2, 3)


def volume_centroid(verts, faces):
    """Centroid of the solid enclosed by a closed triangle mesh."""
    a, b, c = verts[faces[:, 0]], verts[faces[:, 1]], verts[faces[:, 2]]
    vol = np.einsum("ij,ij->i", a, np.cross(b, c)) / 6   # signed tetra volumes
    return (vol[:, None] * (a + b + c) / 4).sum(0) / vol.sum()


def rhos(shape, workdir):
    """(ρ from origin, ρ from volume centroid, centroid offset / mean R)."""
    verts, faces = make_mesh(shape, workdir)
    c = volume_centroid(verts, faces)
    mean_r = np.linalg.norm(verts, axis=1).mean()
    return roughness_ratio(verts), roughness_ratio(verts - c), np.linalg.norm(c) / mean_r


def rho_of(shape, workdir, about="origin"):
    origin, centroid, _ = rhos(shape, workdir)
    return origin if about == "origin" else centroid


def solve_sigma(base, rho_target, workdir, about="origin", lo=0.001, iters=25,
                step=0.025, sigma_max=1.5):
    """σ giving ρ = rho_target on this seed's mesh.

    A coarse scan in σ finds the first bracket where ρ crosses the target,
    then bisection refines it. Origin-ρ grows monotonically with σ, but
    centroid-ρ of an l_min = 1 particle levels off (about 77% for Γ = 50°,
    seed 1): if the target is never reached, the σ of the largest ρ on the
    scan is returned and the caller reports the shortfall.
    """
    calls = 0

    def rho(sigma):
        nonlocal calls
        calls += 1
        return rho_of({**base, "sigma": sigma}, workdir / f"s{calls}", about)

    grid = np.round(np.arange(step, sigma_max + step / 2, step), 3)
    values = []
    for s in grid:
        values.append(rho(s))
        if values[-1] >= rho_target:
            break
    else:
        return float(grid[int(np.argmax(values))])
    hi = float(grid[len(values) - 1])
    lo = float(grid[len(values) - 2]) if len(values) > 1 else lo
    for _ in range(iters):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if rho(mid) < rho_target else (lo, mid)
        if hi - lo < 2e-4:
            break
    return round((lo + hi) / 2, 3)


def main():
    rows = []
    cache = {}
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        for i, (series, g_target, r_target, about, *opt) in enumerate(TARGETS):
            seed = opt[0] if opt else SEED
            lmin = lmin_for(g_target)
            nu = solve_nu(g_target, lmin)
            base = {"power_law": nu, "lmin": lmin, "lmax": LMAX, "seed": seed,
                    "rows_per_octant": ROWS_PER_OCTANT}
            key = (nu, lmin, r_target, about, seed)
            if key not in cache:
                sigma = solve_sigma(base, r_target, tmp / f"t{i}", about)
                cache[key] = (sigma, *rhos({**base, "sigma": sigma}, tmp / f"final{i}"))
            sigma, rho_origin, rho_centroid, offset = cache[key]
            rho = rho_origin if about == "origin" else rho_centroid
            gamma = correlation_angle(base)
            rows.append({
                "series": series,
                "target_gamma_deg": g_target, "target_rho_pct": r_target,
                "sigma": sigma, "nu": nu, "lmin": lmin, "lmax": LMAX,
                "seed": seed, "rows_per_octant": ROWS_PER_OCTANT,
                "rho_measured_from": about,
                "gamma_deg": round(gamma, 2), "rho_pct": round(rho, 1),
                "rho_origin_pct": round(rho_origin, 1),
                "rho_centroid_pct": round(rho_centroid, 1),
                "centroid_offset_pct": round(offset * 100, 1),
                "gamma_ok": abs(gamma - g_target) <= GAMMA_TOL,
                "rho_ok": abs(rho - r_target) <= RHO_TOL,
            })
            r = rows[-1]
            print(f"{series:14s} Γ {g_target:>3}° ρ {r_target:>5.0f}% -> σ {sigma:<6} ν {nu:<6} "
                  f"l {lmin}-{LMAX}: Γ {r['gamma_deg']:5.2f}° ρ {r['rho_pct']:5.1f}% ({about}; "
                  f"origin {r['rho_origin_pct']}%, centroid {r['rho_centroid_pct']}%, "
                  f"offset {r['centroid_offset_pct']}%)  "
                  f"{'ok' if r['gamma_ok'] and r['rho_ok'] else 'OUT OF TOLERANCE'}",
                  flush=True)

    with OUT_CSV.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {OUT_CSV.relative_to(REPO)}")


if __name__ == "__main__":
    main()
