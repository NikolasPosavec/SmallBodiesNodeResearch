# Refractive-index (n × k) sweep on the Γ 7°, ρ 100% particle

## What was run

- **Particle:** the Γ = 7°, ρ = 100% Gaussian particle from the Dec 10 Γ/ρ sweep (GS σ = 0.153, ν = 0.372, degrees 2–20, seed 1). The mesh is byte-identical to the one used on Dec 8, and a fresh GS rebuild gives the same file. Measured on the mesh: Γ = 7.00°, ρ = 99.98%. Figure 1 shows it next to the Dec 3 screening particle (Γ ≈ 27°, ρ ≈ 90%).
- **Grid:** n = 1.3, 1.4, …, 1.9 × k = 0, 0.05, 0.5 (21 runs), exactly as on Dec 3. Solid particle, size parameter x = 20, 20,000 rays, 5° bins, ray seed 12345. The Dec 3 script was reused with only the mesh changed.
- **Check:** the Dec 3 point n = 1.6, k = 0.05 was rerun on the old particle through the updated script. The output is byte-identical to Dec 3, so nothing but the particle changed.
- **Low-noise k = 0:** the 7 k = 0 points were also run with 200,000 rays (same settings and ray seed). Both versions are kept. The figures use the 200k runs for k = 0.
- **Run time:** 1 h 37 min for all 28 runs, 4 at a time. This particle is 10 to 30 times slower than the screening particle (e.g. n = 1.9, k = 0 at 20k rays: 504 s vs 33 s).

![Figure 1. The two particles at the same scale. Left: the Dec 3 screening particle. Right: the Γ 7°, ρ 100% particle used here.](plots/particles.png)

## Main findings

1. **The rough, small-Γ particle lowers the polarization for k = 0 and k = 0.05. It changes k = 0.5 only a little (Figure 5).** P_max (smoothed, see below) at n = 1.3 / 1.6 / 1.9:
   - k = 0: 0.077 / 0.061 / 0.071, against 0.217 / 0.184 / 0.115 on the screening particle.
   - k = 0.05: 0.42 / 0.52 / 0.64, against 0.90 / 0.82 / 0.76.
   - k = 0.5: 0.837 / 0.895 / 0.919, against 0.862 / 0.915 / 0.943.
2. **k = 0.05: the sharp peak is gone, and P_max now rises with n.** On the screening particle the curve had a sharp peak at 70–85° plus a broad shoulder at smaller angles. The shoulder overtook the peak at n ≥ 1.8, which made the peak angle jump to 55°. On this particle there is a single broad hump. Its maximum moves smoothly from 95° (n = 1.3) to 70° (n = 1.8–1.9), with no jump. The low-angle side still grows with n, but it is about half as strong: −S12/S11 at 45° is 0.10 / 0.23 / 0.34 for n = 1.3 / 1.6 / 1.9, against 0.19 / 0.49 / 0.71 before.
   - **Why (tested):** we reran the k = 0.05 points with sirismp's `max_scattering 1`, which keeps only light reflected once from the outer surface. On this particle only 15% / 41% / 62% of the scattered light (n = 1.3 / 1.6 / 1.9) is such a single reflection, against 42% / 70% / 84% on the screening particle. The rest has interacted with the particle more than once. At k = 0.5 that remainder is only 9–15%, so at k = 0.05 it is mostly light that travelled through the material. The bumps (about 0.4 λ) are much thinner than the absorption length at k = 0.05 (about 1.6 λ), so light can pass through them and come out weakly polarized. This dilutes the reflected light more at low n, where less light is reflected; that is why P_max rises with n here.
3. **k = 0.5 no longer matches Fresnel exactly (Figure 7).** On the screening particle P_max matched the single-reflection Fresnel value to within 0.001 at every n. On this particle it is 0.017–0.029 below Fresnel at all 7 n. The angle still agrees to within one bin. The gap is concentrated at small scattering angles: −0.02 to −0.13 at 15–55°, while at 100–160° the curve agrees with Fresnel to within ±0.02. Q_sca also drops, from 0.125–0.170 to 0.077–0.114. With `max_scattering 1` the curve falls back on Fresnel (rms deviation 0.003). The single reflection itself still follows Fresnel; the extra 9–15% of light that touched the surface more than once pulls it down. Small scattering angles mean grazing incidence, and on this spiky surface a grazing reflection often hits the next bump. So surface reflection by itself is still shape-independent, but **a sufficiently rough particle adds multiply scattered light even at k = 0.5.** The Dec 8 amorphous carbon run on this particle (n 2.14, k 0.805) shows the same thing, but smaller: 0.903 at 50° against Fresnel 0.912 at 45°.
4. **k = 0: P_max is low (0.054–0.077) and nearly flat in n.** The curve is a broad, low hump from about 60° to 120°, so its peak angle is poorly defined. At n = 1.3 the 200k curve stays within 0.006 of its maximum from 95° to 110°. The jump in angle from 110° (n = 1.4) to 80° (n = 1.5) in Figure 3 reflects that flat top, not a moving feature.
5. **The forward negative branch at k = 0 is real, and weaker than on the screening particle (Figure 4, right).** At 200k rays: −0.028 at 30° (n = 1.3), −0.026 (1.4), −0.021 (1.5), −0.017 (1.6), −0.008 (1.7), and none at 1.8–1.9. The per-bin noise there is ±0.003, so n = 1.3–1.7 pass the test. The trend with n is the same as on Dec 3 (−0.050 at 35° for n = 1.3, fading by n ≈ 1.7), but the branch is about half as deep and 5° closer to the forward direction.
6. **No backscatter negative branch at any n or k.** At 200k rays the deepest k = 0 values are −0.011 at 170–175° (n = 1.8 and 1.9). These are single bins in the noisiest part of the curve, about 2σ there. At 20k rays, n = 1.6 and 1.8 had dips of −0.029 and −0.034 at 175°. Both disappear at 200k rays (−0.002 and −0.011), which confirms the Dec 3 conclusion that dips like these are noise.

![Figure 2 (as Dec 3 Figure 1). −S12/S11 vs scattering angle on the Γ 7°, ρ 100% particle, one panel per k, one curve per n (bold: n = 1.3, 1.6, 1.9). k = 0 from the 200,000-ray runs; k = 0.05 and 0.5 from 20,000 rays. 5° bins.](plots/fig1_pol_vs_angle.png)

![Figure 3 (as Dec 3 Figure 3). P_max and its angle vs n, one line per k. P_max here is the smoothed value (maximum of the 3-bin running mean). k = 0 from the 200,000-ray runs, k = 0.05 and 0.5 from 20,000 rays. Diamonds: the Dec 8 named-material runs on this same particle (water ice, pyroxene, olivine), edge colour = nearest grid k.](plots/fig3_pmax_vs_n.png)

![Figure 4 (as Dec 3 Figure 4). Negative polarization vs n: minimum at angles ≥ 90°, backscatter inversion angle, and the forward-side minimum (k = 0 only). k = 0 from the 200,000-ray runs; dotted crosses are the same points at 20,000 rays. Filled markers pass the significance test (below −2σ at that angle and not a single-bin spike). Open markers do not.](plots/fig4_negative_branch.png)

![Figure 5. P_max vs n on both particles: Γ 7°, ρ 100% (solid) and the Dec 3 screening particle (dashed), one colour per k. Both use the smoothed P_max. k = 0 is from 200,000 rays for the new particle but only 20,000 for the screening particle; all other points are 20,000 rays.](plots/fig5_compare_particles.png)

## How P_max is determined, and what the 200k runs show

**Dec 3 definition:** P_max was the single highest 5° bin of −S12/S11 between 5° and 175°, from one 20,000-ray run. For a curve that is low and flat, like k = 0, this picks the bin with the largest upward noise, so P_max comes out high and its angle jumps around. On the screening particle at n = 1.3, the Dec 3 value of 0.280 at 60° is one bin sitting 0.063 above the 3-bin mean around it (0.217).

**New, more reliable definition (used in all figures here):** take the 3-bin running mean of −S12/S11 first, then its maximum. This has 1/√3 of the per-bin noise. Both values are in `results.csv`.

**k = 0 on this particle, raw vs smoothed, 20k vs 200k rays** (Figure 6):

| n | raw, 20k | smoothed, 20k | raw, 200k | smoothed, 200k |
|---|---|---|---|---|
| 1.3 | 0.088 at 115° | 0.079 at 110° | 0.079 at 110° | 0.077 at 105° |
| 1.4 | 0.059 at 100° | 0.056 at 115° | 0.062 at 115° | 0.058 at 110° |
| 1.5 | 0.067 at 70° | 0.061 at 75° | 0.055 at 85° | 0.054 at 80° |
| 1.6 | 0.067 at 70° | 0.065 at 75° | 0.064 at 75° | 0.061 at 75° |
| 1.7 | 0.088 at 75° | 0.071 at 80° | 0.069 at 80° | 0.065 at 80° |
| 1.8 | 0.086 at 70° | 0.079 at 70° | 0.070 at 75° | 0.066 at 80° |
| 1.9 | 0.086 at 80° | 0.079 at 75° | 0.074 at 75° | 0.071 at 80° |

- **At 20k rays the raw and smoothed values differ by 0.007 on average (up to 0.017). At 200k they differ by 0.003 (at most 0.004).**
- Taking the smoothed 200k value as the best estimate, the raw 20k P_max is high by 0.013 on average, about 20% of P_max itself. The smoothed 20k value is high by 0.005 (between −0.002 and +0.013). Its angle is within 5° of the 200k angle for 6 of the 7 n. The raw 20k angle differs from the raw 200k angle by up to 15° (n = 1.4 and 1.5).
- Smoothing has a cost on sharp, real peaks: it lowers them. On a smooth curve (k = 0.5) the cost is 0.005. On the sharp k = 0.05 peak of the screening particle it is 0.017 (0.914 → 0.897).
- **Real at k = 0:** the broad hump (P_max 0.054–0.077 at 75–110°) and the forward negative branch at 30° for n ≤ 1.7. Both look the same at 20k and 200k. **Noise at k = 0:** the single-bin peaks that set the raw 20k P_max (e.g. 0.088 at 115° for n = 1.3, 0.088 at 75° for n = 1.7), the ±15° wobble of the peak angle, and the 175° dips.
- **Noise level of this particle:** ±0.0105 per bin at 20k rays (k = 0), measured from the 20k−200k differences, and ±0.003 at 200k. Bins near 180° are noisier because they cover little solid angle: 0.015–0.021 at 165–175°. The significance test now uses this angle-dependent noise.

![Figure 6. k = 0 on the Γ 7°, ρ 100% particle at 20,000 rays (light) and 200,000 rays (dark), same ray seed, for n = 1.3, 1.6, 1.9. Triangles: raw P_max (single highest bin). Stars: smoothed P_max (maximum of the 3-bin running mean).](plots/fig6_noise_k0.png)

![Figure 7. k = 0.5 vs the Fresnel single-reflection curve, n = 1.3, 1.6, 1.9. Solid: normal runs; dotted: the same runs with only single reflections kept (sirismp max_scattering 1). Bottom row: difference from Fresnel. The screening particle (orange) matches Fresnel either way. The Γ 7° particle (blue) matches it only when multiply scattered light is removed.](plots/fig7_k05_fresnel.png)

## Named materials on this particle

The Dec 8 runs on this same particle (same settings) fall where their n and k put them (diamonds in Figure 3):
- **Water ice** (n 1.308): smoothed P_max 0.090 at 105°, against 0.079 at 110° for the n = 1.3, k = 0 grid point at the same 20k rays (0.077 at 200k). The difference is within the 20k-ray noise.
- **Iron-rich pyroxene** (k 0.021): 0.292, between the k = 0 and k = 0.05 lines (0.064 and 0.545 at its n).
- **Olivine** (k 0.066): 0.694, between the k = 0.05 and k = 0.5 lines (0.574 and 0.911).
- **Amorphous carbon** (n 2.14, outside the grid): 0.903 at 50°, 0.009 below Fresnel (see finding 3).

## Results at n = 1.3, 1.6, 1.9

P_max is the smoothed value, with the raw value in brackets. k = 0 is from 200k rays; the rest are from 20k. "n.s." means not significant.

| n | k | P_max, Γ 7°, ρ 100% | P_max, screening (Dec 3) | Fresnel | forward min (k = 0) | backscatter min |
|---|---|---|---|---|---|---|
| 1.3 | 0 | 0.077 at 105° (0.079) | 0.217 at 60° (0.280) | — | −0.028 at 30° | −0.005 (n.s.) |
| 1.6 | 0 | 0.061 at 75° (0.064) | 0.184 at 75° (0.203) | — | −0.017 at 30° | −0.002 (n.s.) |
| 1.9 | 0 | 0.071 at 80° (0.074) | 0.115 at 80° (0.123) | — | none | −0.011 at 170° (n.s.) |
| 1.3 | 0.05 | 0.422 at 95° (0.470) | 0.897 at 70° (0.914) | — | — | none |
| 1.6 | 0.05 | 0.525 at 80° (0.540) | 0.816 at 80° (0.824) | — | — | none |
| 1.9 | 0.05 | 0.635 at 70° (0.654) | 0.761 at 55° (0.787) | — | — | none |
| 1.3 | 0.5 | 0.837 at 70° (0.838) | 0.862 at 70° (0.867) | 0.868 at 70° | — | none |
| 1.6 | 0.5 | 0.895 at 60° (0.904) | 0.915 at 60° (0.921) | 0.921 at 60° | — | none |
| 1.9 | 0.5 | 0.919 at 55° (0.929) | 0.943 at 55° (0.948) | 0.949 at 55° | — | none |

All 21 grid points at both ray counts are in `results.csv`.

## Diffraction in SIRIS4 / sirismp

**There is no diffraction option.** sirismp is pure ray tracing.
- **No such input.** Every input keyword sirismp reads is listed in the code: `nrays`, `check_time_after_nrays`, `allocated_time_in_hours` (`multi-particle/tracer.cpp`, lines 4–7); `nbins`, `nbins_fine_details_start`, `nbins_fine_details`, `force_interaction` (`detector.hpp`, 24–29); `ignore_absorption`, `prevent_TR`, `max_scattering`, `I_cutoff_limit`, `killswitch_start`, `wavelen`, `mesh_scale`, `beam_radius` (`physicsengine.hpp`, 45–53); `seed`, `mesh`, `centralize` (`main.cpp`, 30–39); and the material and output-file lines. None of them concern diffraction. Searching the sources of all three programs (`src/`, `multi-particle/`, `single-particle/`, `single-two-layer-particle/`) and the README for "diffraction", "Fraunhofer", "Kirchhoff", "Airy" or "Bessel" finds nothing.
- **What happens to the light that would diffract.** Rays that miss the particle are only counted (`physicsengine.hpp`, 239–240) and are left out of the output. S11 is normalized over the rays that hit the particle and were scattered (`detector.hpp`, 147–150). The wavelength is used only to set the absorption length (`physicsengine.hpp`, 121).
- **Background.** The original SIRIS paper, which the README cites first (Muinonen et al. 1996, JQSRT 55, 577), splits the scattering into a forward-diffraction part, computed in the Kirchhoff approximation, and the ray-optics part. The SIRIS4 code here contains only the ray-optics part.
- **What it means for our results.** There is no forward diffraction peak in S11 (Dec 3 caveat). Kirchhoff diffraction is unpolarized (S12 = 0). For a particle with x = 20, its main lobe ends at about 11° (first zero of 2J₁(x sin θ)/(x sin θ)). So adding it would mostly lower −S12/S11 and raise S11 below about 15–20°, and would hardly change P_max at 55–110°. This is an estimate; nothing was implemented. Adding it as a post-processing step on outputS.out would be possible if wanted.

## Caveats

- **Ray optics, and this particle is at its limit.** At x = 20 the Γ 7° bumps are about 0.4 λ across, well below the scale where ray optics is valid. The two mechanisms that make this particle differ from the screening particle are light passing through thin bumps (k = 0.05) and repeated reflection between bumps (k = 0.5). Both happen on exactly that sub-wavelength scale. Wave optics would smooth such features out, so these shape effects may be overstated. A wave-optics check of one point would settle it.
- **One particle and one GS seed.** The Dec 8 seed yardstick (Γ 7°, ρ 80%, seeds 1–3) changed P_max by about ±0.03 for pyroxene and ±0.012 for water ice. Differences smaller than that between the two particles are not shape effects we can claim.
- **One ray seed.** The 200k runs reuse seed 12345, so their first 20,000 rays are the 20k run. This is accounted for in the noise estimate (σ₂₀ₖ = rms(20k − 200k)/√0.9).
- **The screening particle's k = 0 points are still 20k-ray runs.** In Figure 5, its k = 0 line therefore carries about ±0.006 noise in the smoothed P_max and a small upward bias.
- **Angles are only good to ±2.5° (5° bins).** For k = 0 the peak angle is ill-defined anyway, because the maximum is flat (finding 4).

## Questions for Dr. Kolokolova

1. **Wave-optics check:** the Γ 7° bumps are about 0.4 λ at x = 20, and the two mechanisms found here (light through bumps at k = 0.05, repeated reflections at k = 0.5) act on that scale. Could your Sh-matrix code compute one point on this shape, for example n = 1.6, k = 0.05, to tell whether these effects are real? Or should Γ 7° shapes only be used at larger x?
2. **Diffraction:** should we add a Kirchhoff diffraction term in post-processing (as the original SIRIS did), or keep pure ray optics and compare with other results only above about 20°?
3. **P_max definition:** may we adopt the smoothed P_max (maximum of the 3-bin running mean), with 200k rays for transparent (k = 0) cases, as the standard from now on? The cost is a slightly lower value on sharp real peaks (0.005–0.017 here).

<!-- docx:skip -->
## Files (`sweeps/nk_g7r100/`)

- `check_particle.py`, `particle.json`: step 1 (particle check, Γ and ρ, render `plots/particles.png`).
- `run_g7r100.py`: runs everything through `sweeps/run_nk_sweep.py`'s `run_one()`. `timing_calibration.csv` holds the 2,000-ray timing runs; `run_g7r100.log` is the sweep log.
- `runs/rays20k/`, `runs/rays200k/`: one folder per run (`input.in`, sirismp output, `params.json`).
- `check_dec3/n1.60_k0.050/`: the Dec 3 reproduction (`comparison.txt`: byte-identical).
- `analyze_g7r100.py`: writes `results.csv`, `pmax_raw_vs_smoothed.csv`, `noise_profile.csv`, `fresnel_check.csv`, `materials_compare.csv` and `plots/fig1`–`fig7`.
- `diag_single_reflection.py`, `diag_single_reflection/`: the `max_scattering 1` runs (`summary.csv`).
- `build_docx.js`: builds `nk_sweep_g7r100.docx` from this file.
<!-- /docx:skip -->
