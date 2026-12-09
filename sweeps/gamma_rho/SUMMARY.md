# Shape sweep in the paper's parameters (Γ and ρ), across materials and sizes

For the Dec 10 meeting. Particles follow Ito, Kolokolova et al. (2022): correlation
angle Γ and roughness ratio ρ, instead of the single-GS-parameter sweep of Nov 18.

## Main result: shape matters or not depending on material and size together, through 2kx

- **Pyroxene's shape spread** (range of P_max over the size shapes) falls from **0.31
  at x = 20 to 0.033 at x = 200 and 0.008 at x = 2000**, where every shape sits on
  the Fresnel single-reflection curve. Olivine is already on that curve at x = 200,
  and carbon is flat at every size.
- So shape matters only while light can get through the grain. 2kx, the absorption
  optical depth over one radius, combines material (k) and size (x) into one number.
  Once 2kx is about 25 or more, the grain acts like its surface reflection and shape
  no longer matters (section 3).
- **Water ice gives the same result at every size, but that is a limitation of ray
  optics, not a result about ice.** With no absorption, ray optics has no length
  scale, so size cannot matter. Her wave-optics (Sh-matrix) results would be needed
  to see how ice changes with size.
- At x = 20, shape matters a lot for every material except carbon (section 1). One
  of those x = 20 effects, the pyroxene jump between Γ 7° and 15°, may be a
  ray-optics artifact (see the Caveats).

## What was run

- **Shapes (11):** a Γ series at ρ ≈ 80% (Γ = 7°, 10°, 15°, 20°, 30°, 50°) and a
  ρ series at Γ = 7° (ρ = 10%, 20%, 40%, 60%, 80%, 100%). Γ 7°, ρ 80% belongs to
  both. All are GS seed 1, 40 rows per octant (12,800 facets). ν, l_min, l_max set Γ;
  σ was then tuned on the mesh to hit ρ. Every shape is within Γ ±2° and ρ ±5%
  (`settings.csv`, `plots/particles_grid.png`).
  - Degrees 2–20 for Γ ≤ 30°. Γ = 50° needs degree 1 (with l_min = 2, Γ stops at
    33.6°), which makes it a smooth, potato-shaped particle. Its ρ (80%) is measured
    from the origin, as in the paper's Eq. 7. Measured from the particle's centre
    it would be 38%, because degree 1 mostly shifts the shape sideways.
- **Materials (4):** red-filter n, k from `screening/materials.csv`: amorphous carbon
  (2.14, 0.805), iron-rich pyroxene (1.675, 0.0212), olivine (1.743, 0.066), water
  ice (1.308, 1.4 × 10⁻⁸). Solid grains.
- **Ray tracing:** 20,000 rays, 5° bins, ray seed 12345, otherwise the settings of the
  Nov 19 screen. Sizes x = 20 (all 11 shapes) and x = 200 and 2000 (Γ 7°, 20°, 50°
  at ρ 80%, plus Γ 7° at ρ 10%), using the same mesh files.
- **Yardstick:** the Γ 7°, ρ 80% particle redrawn with GS seeds 2 and 3 (σ re-tuned
  so each also has ρ = 80.1%), for pyroxene and water ice.
- **80 runs, no failures, about 46 minutes of compute** (x = 20: 34 min; the larger
  sizes are fast because absorption ends the rays sooner).

P_max is the maximum of −S12/S11 between 5° and 175°.

## 1. Does polarization change across her Γ and ρ ranges? (x = 20)

| Material | Γ series P_max (Γ 7 → 50°) | ρ series P_max (ρ 10 → 100%) | Which matters more |
|---|---|---|---|
| Amorphous carbon | 0.90–0.91 (range 0.007) | 0.90–0.91 (range 0.009) | neither: flat, within noise |
| Iron-rich pyroxene | 0.35, 0.48, 0.65, 0.64, 0.62, 0.66 (range 0.31) | 0.64, 0.71, 0.63, 0.43, 0.35, 0.31 (range 0.40) | both large; ρ somewhat more |
| Olivine | 0.77, 0.86, 0.88, 0.86, 0.82, 0.85 (range 0.11) | 0.82, 0.86, 0.92, 0.85, 0.77, 0.70 (range 0.22) | ρ, about 2× Γ |
| Water ice | 0.09, 0.09, 0.18, 0.23, 0.26, 0.43 (range 0.34) | 0.46, 0.34, 0.12, 0.10, 0.09, 0.10 (range 0.37) | both large, about equal |

Figures: `plots/fig1_pol_x20.png` (curves), `plots/fig2_pmax_x20.png` (P_max).

- **Yes, for every material except carbon.** Her ranges do give very different
  results, unlike the Nov 18 sweep, which stayed near Γ ≈ 27°.
- **Pyroxene:** the Γ effect is concentrated at small Γ. P_max rises from 0.35
  (Γ 7°) to 0.65 (Γ 15°) and is flat after that (0.62–0.66, within the seed-to-seed
  spread). In the ρ series it peaks at ρ 20% (0.71), then falls to 0.31 at ρ 100%.
  - **The Γ 7° → 15° jump (0.35 → 0.65) may be a ray-optics artifact.** The Γ 7°
    bumps are about 0.4 λ across at x = 20, too small for ray optics to handle
    properly, so this jump is the result most in need of a check against her
    Sh-matrix calculations.
- **Olivine:** a smaller version of pyroxene. The lowest P_max is at the roughest
  particles (Γ 7°, high ρ).
- **Water ice:** P_max grows with smoothness (large Γ, small ρ). Smooth ice grains
  show the features of a transparent sphere: a peak near the Brewster angle
  (75–85°) and a rainbow bump near 135°. Rough ones (Γ 7°, ρ ≥ 40%) are almost
  flat (P_max about 0.1). Only water ice shows negative polarization: −0.025 to −0.077
  at 35–45° on the forward side for every shape (deepest for the smoothest), as in
  the n × k sweep. No material has a backscatter negative branch.
- **How big is "different particle, same statistics"?** For Γ 7°, ρ 80%, seeds
  1, 2, 3 give P_max 0.349, 0.365, 0.307 for pyroxene (range 0.06, rms curve
  difference 0.025) and 0.089, 0.100, 0.076 for water ice (range 0.025, rms 0.013)
  (`plots/fig3_yardstick.png`). The Γ and ρ effects above are 5–15 times this
  seed spread. Differences of 0.06 or less between neighbouring shapes (pyroxene
  at Γ 15–50°, for example) are not resolved by one particle per setting.

## 2. Does the shape effect shrink as k increases?

Yes, once the grain absorbs strongly. At x = 20 (range of P_max over all 11 shapes):

| Material | k | 2kx at x = 20 | P_max range | rms distance from Fresnel |
|---|---|---|---|---|
| Water ice | 1.4 × 10⁻⁸ | 0 | 0.37 | 0.49–0.57 |
| Iron-rich pyroxene | 0.021 | 0.85 | 0.40 | 0.36–0.45 |
| Olivine | 0.066 | 2.6 | 0.22 | 0.08–0.20 |
| Amorphous carbon | 0.805 | 32 | 0.009 | 0.003–0.011 |

- **Carbon is flat, as expected:** every shape lies on the Fresnel single-reflection
  curve, to within 0.003–0.011 rms. Light that enters is absorbed, so only the
  surface reflection is seen, and that depends on the local incidence angle, not on
  the shape.
- Ice and pyroxene are about equally shape-sensitive. The drop happens between
  2kx ≈ 1 and 2kx ≈ 30, so 2kx describes it better than k alone.

## 3. Size test: what matters is 2kx

2kx = 4πk·a/λ is the absorption optical depth over one grain radius (light is
attenuated by e^(−2kx) per radius). Prediction: pyroxene and olivine move to the
Fresnel single-reflection curve and lose their shape dependence as x grows; water
ice cannot change with size in ray optics; carbon stays flat. Measured on the 4 size shapes
(`plots/fig4_pmax_sizes.png`, `plots/fig5_pol_sizes.png`):

| Material | x | 2kx | P_max (Γ7 ρ80, Γ20, Γ50, Γ7 ρ10) | P_max range | rms from Fresnel (mean) |
|---|---|---|---|---|---|
| Pyroxene | 20 | 0.85 | 0.35, 0.64, 0.66, 0.64 | 0.31 | 0.41 |
| Pyroxene | 200 | 8.5 | 0.965, 0.996, 0.998, 0.998 | 0.033 | 0.016 |
| Pyroxene | 2000 | 85 | 0.990, 0.997, 0.998, 0.998 | 0.008 | 0.005 |
| Olivine | 20 | 2.6 | 0.77, 0.86, 0.85, 0.82 | 0.09 | 0.11 |
| Olivine | 200 | 26 | 0.990, 0.997, 0.998, 0.998 | 0.008 | 0.005 |
| Olivine | 2000 | 264 | 0.991, 0.997, 0.998, 0.998 | 0.007 | 0.005 |
| Water ice | 20, 200, 2000 | ≈ 0 | 0.09, 0.22–0.23, 0.43, 0.46 | 0.37 | 0.52 |
| Carbon | 20, 200, 2000 | 32–3220 | 0.91 for all | 0.005–0.007 | 0.005 |

**The prediction holds on every count:**
- **Pyroxene** goes from a 0.31 spread at x = 20 to 0.033 at x = 200 and 0.008 at
  x = 2000. Only the roughest particle (Γ 7°, ρ 80%) is still slightly off at x = 200:
  0.965 against 0.996–0.998, and 0.054 rms from Fresnel. At x = 2000 all four are on
  the Fresnel curve (the Fresnel maximum is 1.00 at 60°; the sim gives 0.990–0.998
  at 60–65°).
- **Olivine** is already on the Fresnel curve at x = 200 (2kx = 26).
- **Water ice** is unchanged by size: the polarization curves at x = 20 and x = 200
  are identical, and x = 2000 differs by at most 0.003. **This is a limitation of
  ray optics, not a result about ice.** Ray optics has no length scale when nothing
  is absorbed, so size cannot matter, and the x = 20 shape dependence (P_max 0.09 to
  0.46) is simply repeated at every size. Her wave-optics results would be needed
  to see size effects for ice.
- **Carbon** is flat at every size; x = 200 and 2000 agree to within 0.001.
- **Threshold:** the shape dependence is gone (spread under 0.01, i.e. under the
  noise) by 2kx ≈ 25, mostly gone at 2kx ≈ 8.5, and still large at 2kx ≈ 3
  (olivine at x = 20: 0.09).

**Danielle's runs.** Her x = 200 runs are real for all 12 materials (100,000 rays,
1° bins, near-spherical particle; her diffuse-inclusion setting was effectively off,
see Oct 28 notes). Rebinned to 5° and compared with our Γ 7°, ρ 80% particle at
x = 200, the rms difference is 0.009 for carbon and 0.009 for olivine (shape doesn't
matter), 0.054 for pyroxene (our roughest particle is not quite converged), and
**0.21 for water ice**. Her near-sphere ice shows the Brewster peak and a rainbow
(P_max 0.51), while the rough particle is flat. That is the ice shape dependence
again, independent of our runs. For x = 2000 none of her runs can be used: the only
real one is Halley-like dust (not one of these materials), and all 36 `*nm` batch
folders are identical placeholder copies.

## Caveats

- **Ray optics only.** SIRIS is geometric optics, so the wave effects in her
  Sh-matrix results (interference, and the backscatter negative branch that comes
  from it) cannot appear here. Ray optics is much more trustworthy at x = 200 and
  2000 than at x = 20. At x = 20 the Γ 7° bumps are smaller than the wavelength:
  their correlation length is 0.12 of the radius, which is about 0.4 λ at x = 20,
  4 λ at x = 200 and 40 λ at x = 2000. So **the x = 20 results for Γ 7–10° are the
  least reliable**. For Γ 50° the scale is about 2.7 λ even at x = 20. This is why
  the pyroxene jump from Γ 7° to 15° is flagged as possibly an artifact.
- **No size effect for transparent grains.** With k ≈ 0, ray optics is scale-free,
  so the water ice results are the same at every x by construction. Real ice grains
  should change with size through wave effects that SIRIS cannot show.
- **Noise.** Absorbing grains and rough shapes have about ±0.015 per 5° bin (rough
  ice: ±0.009). **Smooth, transparent grains are noisier.** Rerunning three ice
  cases with a different ray seed (`noise_check/`) gave ±0.03 per bin for Γ 7° ρ 10%
  and Γ 50°, with single bins off by up to 0.15. P_max for smooth ice is good to
  about ±0.04 (0.456 vs 0.433; 0.427 vs 0.381). The ice features themselves
  reproduce.
- **One particle per setting.** The seed yardstick (above) sets the resolution:
  ±0.03 in P_max for pyroxene and ±0.012 for ice at Γ 7°, ρ 80%.
- **Γ is matched, not the spectrum.** GS uses a power-law c_l. The paper's Gaussian
  correlation (Eq. 5) has the same Γ but a different spread over degrees, so
  same-Γ particles are not identical to hers (docs/README.md, section 3C).
- **Angles** are only good to ±2.5° (5° bins).

## Questions for Dr. Kolokolova

1. Can the pyroxene Γ 7° → 15° jump at x = 20 (P_max 0.35 → 0.65) be checked
   against her Sh-matrix results? The Γ 7° bumps are about 0.4 λ, so it may be a
   ray-optics artifact.
2. For the database, one particle per (Γ, ρ), or an average over 3–5 seeds? Averaging
   4 seeds would halve the seed spread measured by the yardstick.
3. Γ = 50°: keep ρ measured from the origin (her Eq. 7), or from the particle's centre?
   (Measured from the centre, ρ 80% cannot be reached with seed 1; it levels off at 77%.)
4. Since absorbing grains reduce to the Fresnel curve once 2kx ≳ 25, should the
   database compute those analytically and spend ray tracing only on low-k materials?
5. Is it worth adding her Eq. 5 covariance to GS so the particles match hers exactly,
   not just in Γ?

## Files

- `find_settings.py`, `settings.csv`: GS settings for each Γ/ρ target.
- `render_gamma_rho.py`, `shapes/*/GS-input.in`: meshes (rebuilt from GS-input.in;
  the .off files are not committed) and `plots/particles_grid.png`,
  `plots/yardstick_particles.png`.
- `run_gamma_rho.py`: restartable runner, one folder per shape × material in
  `runs/x20`, `runs/x200`, `runs/x2000`; logs `run_*.log`.
- `plot_gamma_rho.py`: figures 1–5, `pmax_table.csv` (every run) and
  `shape_effect.csv` (spreads, Fresnel distances, yardstick, Danielle comparison).
- `noise_check/`: the three water ice runs with ray seed 54321.
