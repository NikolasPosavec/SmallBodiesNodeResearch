# Gaussian-particle light-scattering pipeline

How this repository turns a statistical particle-shape model into intensity and
polarization curves, and how to set it up for a given particle.

*Nikolas Posavec, UMD — prepared for Dr. Ludmilla Kolokolova, November 2026.*
*Code: Danielle Nelson's `gaussianparticle` tools on top of SIRIS4
(University of Helsinki, GPL-3.0).*

---

## 1. Overview

Three programs run one after another:

```
  GS-input.in                     input.in  (n, k, size, rays, angle bins)
       │                               │
       ▼                               ▼
 ┌───────────┐  particle.off   ┌──────────────┐   outputS.out   ┌──────────────┐
 │    GS     │ ──────────────▶ │   sirismp    │ ──────────────▶ │   results    │
 │ (Fortran) │  triangle mesh  │ ray tracing  │  S11 … S44 vs   │ S11, −S12/S11│
 └───────────┘                 └──────────────┘  scattering     │ vs angle     │
  random shape       ▲            (C++/Fortran)  angle          └──────────────┘
                     │
            merge_objs_to_off.py  (only for multi-particle aggregates)
```

1. **GS** makes one Gaussian random sphere: a statistically irregular,
   star-shaped particle, saved as a triangle mesh.
2. **merge** (optional) joins several meshes into one aggregate. It is not used
   for single particles.
3. **sirismp** shoots rays at the particle from random directions (an
   orientation average), follows reflection and refraction with Fresnel's
   equations and absorption inside the material, and collects the scattered
   light into scattering-angle bins. This is geometric optics.
4. The result is the 4×4 scattering (Mueller) matrix per angle bin. From it we
   keep the intensity **S11** and the degree of linear polarization **−S12/S11**.

---

## 2. Generating particle shapes (GS)

A Gaussian random sphere has radius

  r(ϑ, φ) = a · exp( s(ϑ, φ) − β²/2 ),  β² = ln(1 + σ²),

where *s* is a random series of spherical harmonics whose degree-*l* terms have
variance proportional to the coefficient c_l ∝ l^(−ν), for l = l_min … l_max
(the c_l are normalized to sum to 1). The code is `src/sirisgaussiansphere.f`.

The shape is set in a small text file, `GS-input.in`:

| Line | Parameter | What it does physically |
|---|---|---|
| 4 | number of spheres | how many independent shapes to make (we use 1) |
| 5 | seed | random seed; the same seed and parameters give the same shape. 0 or negative = random. |
| 6 | **σ**, relative std of radial distance | overall irregularity: 0.01 ≈ sphere, 0.2–0.3 = strongly irregular |
| 7 | **ν**, power-law index | how fast the c_l fall off with degree. Larger ν means a smoother, more regular shape dominated by the lowest degree. |
| 8 | **l_min**, minimum degree | the largest-scale deformation allowed. l_min = 2 permits overall elongation; l_min = 10 permits only small bumps. |
| 9 | **l_max**, maximum degree | the finest-scale deformation (smallest bumps) |
| 10 | rows per octant | mesh resolution only (30 → 7,200 triangles) |
| 12 | file prefix | output file name |
| 13–17 | output formats | we use OFF (read by sirismp) and optionally OBJ |

The mesh comes out with mean radius *a* = 1. Its physical size is set later in
sirismp (Section 3).

**Effect of σ.** Same seed, ν = 4, degrees 2–10, only σ changes, all drawn to the
same scale:

![Gaussian random spheres with sigma 0.01, 0.1, 0.2, 0.3](img/gallery_sigma.png)

Individual images: [σ 0.01](img/gs_sigma0.01_nu4_l2-10_seed1.png),
[σ 0.1](img/gs_sigma0.1_nu4_l2-10_seed1.png),
[σ 0.2](img/gs_sigma0.2_nu4_l2-10_seed1.png),
[σ 0.3](img/gs_sigma0.3_nu4_l2-10_seed1.png).

**The particle used in the materials screening** (σ 0.2, ν 4, degrees 2–10, seed 1):

<img src="img/screening_particle_sigma0.2_nu4_l2-10_seed1.png" width="320" alt="Screening particle">

With ν = 4 most of the variance goes into the lowest degree (l = 2 carries 76%
of it for degrees 2–10). The shape is therefore mainly an elongated, lumpy
body with smaller bumps on top. In an earlier one-parameter-at-a-time sweep,
l_max hardly mattered at ν = 4, and l_min = 1 behaved almost like a sphere.

---

## 3. From the paper to the inputs

> **TODO: confirm against paper.** The symbols below are the standard
> Gaussian-random-sphere notation (Muinonen et al.). They still need checking
> against the definitions in your paper before this table is final.

| Paper symbol / meaning | GS or SIRIS parameter | File | Example value | Status |
|---|---|---|---|---|
| **σ**, relative standard deviation of the radial distance | `sig` (line 6) | `GS-input.in` | 0.2 | TODO: confirm against paper |
| **ν**, power-law index of the covariance function (c_l ∝ l^−ν) | `nuc` (line 7) | `GS-input.in` | 4 | TODO: confirm against paper |
| **l_min … l_max**, degree range of the series | lines 8 and 9 | `GS-input.in` | 2 … 10 | TODO: confirm against paper |
| random realization (no symbol; which particle of the ensemble) | seed (line 5) | `GS-input.in` | 1 | TODO: confirm against paper |
| **a**, mean radius → **size parameter x = 2πa/λ** | `mesh_scale` (multiplies the unit-radius mesh) | `input.in` | 20 | TODO: confirm against paper |
| **λ**, wavelength | `wavelen` | `input.in` | 6.2832 (= 2π) | TODO: confirm against paper |
| **m = n + ik**, complex refractive index | `material1 n k …` | `input.in` | `material1 1.743 0.066 0` | TODO: confirm against paper |
| solid (homogeneous) particle: no internal scatterers | third field of `material1` = **0** (diffuse inclusions off) | `input.in` | `0` | TODO: confirm against paper |

**Size rule.** sirismp only uses the ratio of particle size to wavelength.
- If you give a real wavelength (e.g. `wavelen 0.65` for 0.65 µm), then
  `mesh_scale` is the mean radius *a* in the same units (µm).
- If you keep `wavelen 2π` (what all runs here use), then `mesh_scale` equals the
  size parameter x = 2πa/λ directly. Danielle's sizes "20, 200, 2000" are
  therefore x = 20, 200, 2000.

**Solid particles.** The material line is
`material1 n k diffuse [mfp albedo phase_file use_dist [dist_file]]`. With
`diffuse` = 0, sirismp reads nothing after it: there are no internal scatterers,
so the mean free path, single-scattering albedo and phase-matrix fields do not
apply. Light inside the grain is only attenuated by k. A run confirms this when
`Q_abs_diff` = 0 in `details.out`.

---

## 4. Running SIRIS

### Key parameters in `input.in`

One `name value` per line:

| Parameter | Meaning | Screening value |
|---|---|---|
| `nbins` | number of scattering-angle bins over 0–180°; bin width = 180/nbins | 36 (5°) |
| `nrays` | rays launched. With `beam_radius -1` about 73% miss the particle, so ~27% are useful. | 20,000 |
| `material1` | `n k 0` for a solid particle (Section 3) | e.g. `1.743 0.066 0` |
| `mesh`, `mesh_scale` | mesh file and size (Section 3) | `particle.off`, 20 |
| `wavelen` | wavelength in the same units as `mesh_scale` | 2π |
| `seed` | ray random seed (independent of the GS shape seed) | 12345 |
| `max_scattering`, `killswitch_start`, `I_cutoff_limit`, `force_interaction`, `beam_radius` | ray-tracing numerics, kept as in Danielle's runs | 200, 70, 1e-7, 1, −1 |
| `nbins_fine_details_start`, `nbins_fine_details` | optional finer bins near backscattering | not used |

Any parameter can also be overridden on the command line:
`sirismp input.in --nrays 900000 --nbins 180`.

### One particle by hand

```bash
make GS multiparticle                 # builds GS/GS and multi-particle/sirismp
cd some_run_folder
../GS/GS GS-input.in                  # → particle.off (set the prefix to "particle")
../multi-particle/sirismp input.in    # → outputS.out, pmatrix.out, details.out
```

### Materials screening

`screening/run_screening.py` builds one fixed particle (the shape settings are
at the top of the script) and runs every material in `screening/materials.csv`
(columns `name, n, k, source`) as a solid particle:

```bash
python3 screening/run_screening.py            # all materials, 20k rays, 5° bins
python3 screening/run_screening.py --list     # materials and which are done
python3 screening/run_screening.py --shape sigma=0.01 lmin=10 lmax=30 \
    --out screening/sphere_reference           # same screen on Danielle's near-sphere
python3 docs/plot_results.py                  # all plots in docs/img/
```

Each material gets `screening/runs/<material>/` (input, mesh copy, outputs,
`params.json`). The summary is `screening/screening_results.csv`. Finished runs
are skipped on re-runs, and a failed material is logged without stopping the
others. The whole 12-material screen took **under 2 minutes** (4 runs in
parallel on a laptop). Absorbing materials are fast; transparent ones take
longer because rays bounce around inside.

The production run for the chosen material (900k rays, 1° bins) uses the same
script, with its output kept separate from the screen:

```bash
python3 screening/run_screening.py --only "Olivine" --nrays 900000 --nbins 180 \
    --out screening/final_900k_1deg
python3 docs/plot_results.py --results screening/final_900k_1deg
```

---

## 5. Reading the output

### `outputS.out`

One row per angle bin, **nbins + 1 rows**: with `nbins 36` there are 37 rows at
0°, 5°, …, 180°. The first and last bins (0° and 180°) are half-width cones, so
they collect the fewest rays and are the noisiest values.

| Column | 1 | 2 | 3 | 4 | 5 | 6 | … | 17 |
|---|---|---|---|---|---|---|---|---|
| Content | scattering angle θ (degrees, bin centre) | S11 | S12 | S13 | S14 | S21 | … | S44 |

The 16 elements are the scattering-matrix rows in order (S11 S12 S13 S14 S21 …).
S11 is normalized so that ½ ∫ S11(θ) sin θ dθ = 1 over 0–180° (checked
numerically). `details.out` holds the efficiencies: Q_sca (scattered fraction),
Q_abs (absorbed fraction) and Q_abs_diff (absorbed by internal scatterers; 0 for
solid particles).

### Intensity and polarization

- **Intensity:** S11(θ), usually plotted on a log scale.
- **Degree of linear polarization:** P(θ) = −S12(θ) / S11(θ). It is positive when
  the scattered light is polarized perpendicular to the scattering plane, and
  negative for the "negative polarization branch".

Example: Iron-rich olivine (fayalite), screening particle, 20k rays, 5° bins.

<img src="img/example_output.png" width="560" alt="Example S11 and polarization">

### Screening results (Nov 18, 2026)

Screening particle, x = 20, solid, 20,000 rays, 5° bins, 12 materials (red-filter
n, k from Danielle's list). Lines are coloured by the absorption index k, from
light (transparent) to dark (strongly absorbing):

![Polarization vs angle for all materials](img/screening_pol_overlay.png)

![S11 vs angle for all materials, log scale](img/screening_s11_overlay.png)

The same polarization curves, one material per panel:

![Polarization per material](img/screening_pol_panels.png)

What the screen shows:
- **Strongly absorbing materials** (k ≥ 0.27: organics, Halley-like dust,
  amorphous carbon, FeS) give a smooth, high polarization bell peaking at
  40–55°. Light hardly enters these grains, so the curve is essentially Fresnel
  reflection from the outer surface.
- **Transparent materials** (k ≤ 0.0044: ices, tholins, fayalite, forsterite)
  give low polarization (maximum 0.19–0.26) at 60–85°, shaped by light refracted
  through the grain.
- **Intermediate** absorption (pyroxene, k = 0.021; olivine, k = 0.066) lies
  between the two.
- **No negative branch at backscattering.** For θ ≥ 90° no material goes below
  the noise level (about ±0.015 at this ray count). The ices show weak negative
  polarization on the forward side instead (water ice −0.06 at 35°, CO₂ ice
  −0.05 at 40°).

### How much does the shape matter? (Nov 18, 2026)

The same 12 materials were also run on Danielle's near-spherical particle
(σ 0.01, degrees 10–30), with everything else identical. Orange is the
near-sphere and blue the irregular screening particle. The "rms difference" is
the root-mean-square difference of −S12/S11 between the two shapes over
10–170°. Two runs that differ only by Monte Carlo noise differ by roughly 0.02.

![Polarization: near-sphere vs irregular particle, per material](img/shape_effect_panels.png)

| Material group | k | rms difference | What changes |
|---|---|---|---|
| Organics, Halley-like dust, amorphous carbon, FeS | ≥ 0.27 | 0.002–0.003 | nothing: curves identical, surface reflection only |
| Olivine | 0.066 | 0.035 | small: same broad maximum (≈ 0.84); differences mostly between 60° and 90° |
| Ices, tholins, fayalite, forsterite | ≤ 0.0044 | 0.12–0.20 | large: sphere features (forward-side negative branch near −0.1, a second peak near 140–160°) are washed out; the ices' and tholins' maximum falls from ≈ 0.5 to 0.21–0.26 |
| Iron-rich pyroxene | 0.021 | 0.15 | large: maximum keeps its height (0.64 → 0.65) but moves from 95° to 80°, and the curve changes shape |

So **for strongly absorbing materials the particle shape has no effect on
polarization in these runs**, and Danielle's near-sphere results for them would
not change with a more irregular shape. Shape matters for materials that let
light through. Full numbers: `screening/shape_effect.csv`.

---

## 6. Known issues / caveats

- **All of Danielle's batch runs use one near-spherical mesh.** Every
  `batch_runs/<material>_<size>` folder contains the same `siris-output.off`,
  made from the repository default `GS/GS-input.in` (σ 0.01, ν 4, degrees 10–30,
  seed 1), which is essentially a slightly bumpy sphere:

  <img src="img/danielle_batch_particle_sigma0.01_nu4_l10-30_seed1.png" width="280" alt="Danielle's batch particle">

  Regenerating it from that input reproduces her mesh to within 5×10⁻¹⁶, so
  the GS seed is fully reproducible.
- **The 36 `batch_runs/<material>_<N>nm` folders are not real results.** Their
  `outputS.out` files are byte-identical to each other and to
  `multi-particle/example/outputS.out`. They are left untouched but should not
  be used.
- **Material codes in merged meshes are manual.** `GS/merge_objs_to_off.py` joins
  meshes but does not write material codes. sirismp reads them as two extra
  numbers on each face line (`3 i j k <outside> <inside>`), and without them
  every face defaults to "outside = medium 0, inside = material1". That default
  is correct for a single particle, but a multi-material aggregate needs the
  codes added by hand.
- **Material-line labels in Danielle's script are swapped.** sirismp reads
  `n k diffuse mfp albedo …`, but `run_siris_particles.py` writes its `ALBEDO`
  value into the mean-free-path slot and vice versa. Her script also names the
  input phase-matrix file `outputS.out`, the same name sirismp writes its result
  to, so each run overwrites its own input. Neither affects solid particles.
- **The 0° and 180° values are the least reliable.** They are half-width bins
  with very few rays. No forward diffraction peak is added: absorbing particles
  have S11(0°) = 0, because nothing passes straight through them.
- **Geometric optics.** sirismp is a ray-optics code. It does not include wave
  effects such as interference or coherent backscattering, which are thought to
  produce the negative polarization branch of cometary dust. Ray optics also
  becomes more accurate as the particle grows relative to the wavelength, and
  x = 20 is at the small end of that range.
- `multi-particle/example/anneal_sirismp.py` has a hard-coded path to sirismp on
  Danielle's machine and is not used here.

---

### Files

| Path | What |
|---|---|
| `screening/run_screening.py` | materials screening (config block at the top) |
| `screening/materials.csv` | materials list (`name, n, k, source`) |
| `screening/screening_results.csv` | screening summary |
| `screening/shape/` | the screening particle: `GS-input.in`, `particle.off`, `shape.json` |
| `screening/sphere_reference/` | the same screen on Danielle's near-spherical particle |
| `screening/shape_effect.csv` | near-sphere vs irregular comparison per material |
| `docs/render_particles.py` | particle images in `docs/img/` |
| `docs/plot_results.py` | screening plots in `docs/img/` |
