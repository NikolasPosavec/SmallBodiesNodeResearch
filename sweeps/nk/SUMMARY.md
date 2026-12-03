# Refractive-index sweep (n × k grid) on the screening particle

## What was run

- **Grid:** n = 1.3, 1.4, …, 1.9 (step 0.1) × k = 0, 0.05, 0.5, for 21 runs. The 0.3-step reading (n = 1.3, 1.6, 1.9) is a subset; those curves are drawn bold in the figures.
- **Particle:** the same one, and the same mesh file, as the Nov 19 materials screen: a Gaussian random sphere with σ = 0.2, ν = 4, degrees 2–10, seed 1 (correlation angle Γ ≈ 27°), size parameter x = 20. It is solid (uniform material, no diffuse inclusions).
- **Ray tracing:** 20,000 rays, 5° bins, the same random seed and all other settings as the screen. Only n and k change between runs.
- **k = 0** was run as exactly 0; no small stand-in value was needed. The code handles it correctly: no absorption, and all light is scattered (to within 5 × 10⁻⁸).
- **Check:** rerunning olivine through the new script reproduces the Nov 19 screen output byte for byte.

## Main findings

1. **k matters far more than n.** At fixed n, going from k = 0 to k = 0.5 raises the polarization maximum P_max by 0.63 (n = 1.3) to 0.83 (n = 1.9). At fixed k, going from n = 1.3 to 1.9 changes P_max by only 0.08 to 0.20. The n trends are still real: they are 10 to 20 times the noise.
2. **k = 0.5: polarization comes only from surface reflection.** P_max rises steadily with n (0.867 → 0.948) and moves to smaller angles (70° → 55°). At every n, both values match the Fresnel prediction for a single reflection off the surface (to within 0.002, and within one 5° bin). Light that enters the particle is absorbed within about 1/20 of its radius, so it never comes back out. This is also why particle shape made almost no difference for absorbing materials in the Nov 19 comparison.
3. **k = 0.05: P_max falls as n rises** (0.945 at n = 1.4 down to 0.75–0.79 at n = 1.8–1.9). The curve has two features: a sharp peak at 70–85°, and a broad shoulder at smaller angles that grows with n. **The jump in peak angle from 85° (n = 1.7) to 55° (n = 1.9) in Figure 3 is not the peak moving.** The growing shoulder near 55° overtakes the 70–85° peak, which is still there but now lower (at n = 1.9: 0.79 at 55° vs 0.75 at 75°). The polarization stays well below the Fresnel value (about 1.0). Our interpretation, not yet tested: light that passed through the particle and came back out is weakly polarized and dilutes the reflected light.
4. **k = 0: P_max is low and falls with n** (0.280 → 0.123), and its angle moves from 60° to 80–90°. **Only k = 0 gives negative polarization, and only on the forward side:**
   - **Forward side (30–50°), real:** −0.050 at 35° for n = 1.3, then −0.039 (1.4), −0.034 (1.5), −0.034 (1.6), fading to zero by n ≈ 1.7. Runs on the same particle from the materials screen reproduce it: water ice (n = 1.308) gives −0.058 at 35°, and CO₂ ice (n = 1.41) gives −0.051 at 40°.
   - **Backscatter side, no branch above noise at any grid point.** The deepest dips (−0.064 at 175° for n = 1.3, −0.035 at 170° for n = 1.4) are single-bin noise spikes. Water ice is nearly the same input as n = 1.3 (same particle, same rays), yet it gives −0.025 at 165°. CO₂ ice is the same kind of near-twin for n = 1.4 and shows no dip (−0.000). The backscatter inversion angles are therefore within noise as well, and we don't report them as results.
   - With k = 0.05 or 0.5 there is no negative polarization at any angle.

## How the 12 named materials fit

They behave as their n and k predict.
- **Nearly transparent (k ≤ 10⁻⁶):** water ice and CO₂ ice sit on the k = 0 line. P_max is 0.264 vs 0.277 from the grid and 0.238 vs 0.234; the angles are 60° vs 61° and 70° vs 71°.
- **Slightly absorbing (k ≈ 0.001–0.004):** tholin ice, Titan tholins, fayalite and forsterite lie above the k = 0 line by 0.016, 0.041, 0.062 and 0.094. The gap grows with k and n. Even k ≈ 0.001 matters, so the k = 0 line is a lower limit rather than a stand-in for "weakly absorbing" materials.
- **Between grid lines:** pyroxene (k = 0.021, P_max 0.649) lies between the k = 0 and k = 0.05 lines (0.161 and 0.792 at its n). Olivine (k = 0.066, 0.845) lies between the k = 0.05 and k = 0.5 lines (0.767 and 0.936).
- **Outside the grid** (Halley-like dust, organic refractory, amorphous carbon, pyrrhotite): these all match the Fresnel single-reflection value to within 0.003 (for example, 0.956 vs 0.958 for Halley-like dust).

## Results at n = 1.3, 1.6, 1.9 (the 0.3-step reading)

Polarization is −S12/S11. P_max is its maximum, and "min" is its minimum on each side. "n.s." means within the noise.

| n | k | P_max | angle | backscatter min (≥ 90°) | inversion angle | forward min (k = 0 only) |
|---|---|---|---|---|---|---|
| 1.3 | 0 | 0.280 | 60° | −0.064 at 175° (n.s., noise spike) | n.s. | −0.050 at 35° |
| 1.6 | 0 | 0.203 | 75° | −0.000 (n.s.) | n.s. | −0.034 at 50° |
| 1.9 | 0 | 0.123 | 80° | −0.017 (n.s.) | n.s. | +0.009 (none) |
| 1.3 | 0.05 | 0.914 | 70° | +0.004 (none) | none | — |
| 1.6 | 0.05 | 0.824 | 80° | +0.003 (none) | none | — |
| 1.9 | 0.05 | 0.787 | 55° | +0.003 (none) | none | — |
| 1.3 | 0.5 | 0.867 | 70° | +0.004 (none) | none | — |
| 1.6 | 0.5 | 0.921 | 60° | +0.003 (none) | none | — |
| 1.9 | 0.5 | 0.948 | 55° | +0.003 (none) | none | — |

## Caveats: noise at 20,000 rays and 5° bins

- **Expected noise in polarization: about ±0.015 per bin.** This comes from the Nov 10 ray-count study (0.0069 at 100,000 rays and 5° bins, scaled to 20,000 rays). This sweep confirms it: the k = 0 curves scatter by 0.011–0.018 from bin to bin, and water ice (n = 1.308) differs from the n = 1.3, k = 0 run by an rms of 0.015. The absorbing runs are much quieter (about 0.004 at k = 0.5).
- **Treat values above about −0.03 as possible noise.** The most negative of about 18 noisy bins is around −0.028 even with no real signal. This covers the ±5° wiggles in the k = 0 peak angle. Even a single bin below that can be a spike: the backscatter dips at n = 1.3 and 1.4 pass a −2σ test but are not reproduced by the near-twin water-ice and CO₂-ice runs (see finding 4).
- **Angles are only good to ±2.5°** (5° bins).
- **The intensity S11 is noisier:** about 8% per bin for k = 0. The value at exactly 180° comes from a half-width bin and jumps by up to 2× between neighbouring n. For example, at k = 0.5 it goes from 0.24 at n = 1.6 to 0.52 at n = 1.7, while the Fresnel back-reflection changes by only 11%. Don't read trends from S11 at 180° at this ray count.
- **No diffraction, so no forward peak.** S11 at 0° is exactly 0 for k = 0.5 at n ≥ 1.6 (and for amorphous carbon, pyrrhotite and Halley-like dust in the screen). SIRIS ray tracing has no diffraction, so it doesn't produce the forward diffraction peak. For absorbing grains no light goes straight through, so the 0° bin is empty or nearly empty. Forward S11 values should not be compared with wave-optics results.
- **One particle and one ray seed.** For k ≲ 0.05 the results depend on shape; on Nov 18, the shape changed P_max by up to 0.2 for low-k materials.

## Questions for Dr. Kolokolova

1. **n step:** should it be 0.1 (as run) or 0.3? Both readings are in the data; the table above is the 0.3 one.
2. **Finer k steps:** the largest change happens between k = 0 and k = 0.05 (P_max goes from about 0.2 to about 0.8), and the silicates (k = 0.001–0.07) all fall in that gap. Should we add k = 0.001, 0.003, 0.01 and 0.02? That is 4 × 7 = 28 runs at the 0.1 n step, or 4 × 3 = 12 runs at the 0.3 step, on the same particle and settings. From the run times so far, that takes about 5–10 minutes for 28 runs (about 3–5 minutes for 12), with 4 runs in parallel; weakly absorbing runs are the slowest, at up to about 90 s each. Nothing has been run yet.
3. **Production run (900,000 rays, 1° bins):** k = 0.5 is fully described by Fresnel reflection, so it isn't worth the long run. Should the run use n = 1.6, k = 0.05 (shape-sensitive, close to pyroxene and olivine), or the named material we suggested on Nov 19 (iron-rich pyroxene)? Either takes about 20 minutes. Separately, a k = 0 case at more rays would pin down the size of the forward negative branch.

## Figures (`sweeps/nk/plots/`)

- `fig1_pol_vs_angle.png`: polarization vs scattering angle, one panel per k, with a picture of the particle.
- `fig2_s11_vs_angle.png`: S11 vs scattering angle (log scale), same layout.
- `fig3_pmax_vs_n.png`: P_max and its angle vs n, with the named materials shown as diamonds.
- `fig4_negative_branch.png`: the backscatter minimum and inversion angle (both within noise, drawn as open markers), and the forward minimum vs n.

All numbers are in `sweeps/nk/nk_results.csv`, and the materials comparison is in `nk_materials_compare.csv`.
