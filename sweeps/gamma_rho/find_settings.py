"""
Find GS settings that hit the correlation angle Γ and roughness ratio ρ targets
of Ito, Kolokolova et al. (2022), for the shape sweep in her parameters.

Targets
  Γ series at ρ = 80%:  Γ = 7, 10, 15, 20, 30, 50 deg
  ρ series at Γ = 7°:   ρ = 10, 20, 40, 60, 80, 100 %

Method (uses the Γ and ρ definitions from docs/render_particles.py, commit 3245e115)
  1. Γ depends only on the covariance (ν, l_min, l_max), not on σ or the seed.
     Degrees l_min = 2 .. l_max = 20 for every Γ up to 30°; with l_min = 2 Γ
     cannot exceed 33.6°, so Γ = 50° uses l_min = 1 .. 20. ν is solved
     (bisection) so that Γ equals the target, then rounded to 3 decimals.
  2. ρ = (max R − min R) / mean R is measured on the GS mesh (seed 1,
     30 rows per octant). For a fixed seed GS draws the same random field and
     only scales it, so ρ grows monotonically with σ; σ is bisected to hit the
     target ρ, then rounded to 3 decimals and the mesh is rebuilt to report the
     ρ actually obtained.

Writes sweeps/gamma_rho/settings.csv (one row per target) and prints a table.

Usage:
    python3 sweeps/gamma_rho/find_settings.py
"""

import csv
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "docs"))
from render_particles import correlation_angle, make_mesh, roughness_ratio  # noqa: E402

OUT_CSV = Path(__file__).resolve().parent / "settings.csv"

SEED = 1
ROWS_PER_OCTANT = 30
LMAX = 20
GAMMA_TOL = 2.0   # deg
RHO_TOL = 5.0     # percentage points

# (series, target Γ, target ρ)
TARGETS = ([("gamma", g, 80.0) for g in (7, 10, 15, 20, 30, 50)]
           + [("rho", 7, r) for r in (10.0, 20.0, 40.0, 60.0, 80.0, 100.0)])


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


def rho_of(shape, workdir):
    verts, _ = make_mesh(shape, workdir)
    return roughness_ratio(verts)


def solve_sigma(base, rho_target, workdir, lo=0.001, hi=0.6, iters=25):
    """σ giving ρ = rho_target on this seed's mesh (ρ increases with σ)."""
    calls = 0

    def rho(sigma):
        nonlocal calls
        calls += 1
        return rho_of({**base, "sigma": sigma}, workdir / f"s{calls}")

    if rho(hi) < rho_target:
        raise ValueError(f"ρ = {rho_target}% not reached even at σ = {hi}")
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
        for i, (series, g_target, r_target) in enumerate(TARGETS):
            lmin = lmin_for(g_target)
            nu = solve_nu(g_target, lmin)
            base = {"power_law": nu, "lmin": lmin, "lmax": LMAX, "seed": SEED,
                    "rows_per_octant": ROWS_PER_OCTANT}
            key = (nu, lmin, r_target)
            if key not in cache:
                sigma = solve_sigma(base, r_target, tmp / f"t{i}")
                shape = {**base, "sigma": sigma}
                cache[key] = (sigma, rho_of(shape, tmp / f"final{i}"))
            sigma, rho = cache[key]
            gamma = correlation_angle(base)
            rows.append({
                "series": series,
                "target_gamma_deg": g_target, "target_rho_pct": r_target,
                "sigma": sigma, "nu": nu, "lmin": lmin, "lmax": LMAX,
                "seed": SEED, "rows_per_octant": ROWS_PER_OCTANT,
                "gamma_deg": round(gamma, 2), "rho_pct": round(rho, 1),
                "gamma_ok": abs(gamma - g_target) <= GAMMA_TOL,
                "rho_ok": abs(rho - r_target) <= RHO_TOL,
            })
            r = rows[-1]
            print(f"{series:5s} Γ {g_target:>3}° ρ {r_target:>5.0f}% -> σ {sigma:<6} ν {nu:<6} "
                  f"l {lmin}-{LMAX}: Γ {r['gamma_deg']:5.2f}° ρ {r['rho_pct']:5.1f}%  "
                  f"{'ok' if r['gamma_ok'] and r['rho_ok'] else 'OUT OF TOLERANCE'}",
                  flush=True)

    with OUT_CSV.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {OUT_CSV.relative_to(REPO)}")


if __name__ == "__main__":
    main()
