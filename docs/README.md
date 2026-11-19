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

Each image is also labelled with the two quantities your paper uses (Section 3):
the **correlation angle Γ**, which ν and the degree range set, and the
**roughness ratio ρ**, which σ mostly sets.

**Effect of σ.** Same seed, ν = 4, degrees 2–10, only σ changes, all drawn to the
same scale. Γ stays at 27° while ρ grows from 5% to 135%:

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

Paper: G. Ito, L. Kolokolova, D. Petrov, K. M. Pitman (2022), *Packed media
radiative-transfer modeling with Gaussian particles*, JQSRT 291, 108320,
Section 2.3, Eqs. (1)–(7).

The paper and GS use the same Gaussian-random-sphere model (Muinonen), but
parameterize it differently:
- The paper describes a particle by its **correlation angle Γ** and
  **roughness ratio ρ**.
- GS takes **σ** and a **power-law** covariance (ν, l_min, l_max).

The table gives the translation. Sections A–C below explain the three rows that
are not a direct copy.

| Paper symbol / meaning | GS or SIRIS parameter | File | Example value |
|---|---|---|---|
| **R₀**, mean particle radius (Eq. 1) | `mesh_scale` (GS mesh has mean radius 1) | `input.in` | 20 (= x when `wavelen` = 2π) |
| **λ**, wavelength | `wavelen` (same units as `mesh_scale`) | `input.in` | 2π, i.e. x = 2πR₀/λ. Red filter λ = 0.65 µm, so x = 20 ↔ R₀ = 2.07 µm |
| **x = 2πR₀/λ**, size parameter | `mesh_scale` with `wavelen 6.283185307179586` | `input.in` | 20 |
| **β**, standard deviation of the radius logarithm (Eq. 1) | GS input **σ** (line 6), with β = √ln(1 + σ²) (see A) | `GS-input.in` | σ = 0.2 ↔ β = 0.198 |
| **n**, roughness exponent (Eq. 1; n = 1 is the standard model) | no separate input: same shape as GS with β → nβ (see B) | `GS-input.in` | n = 1 |
| **ρ**, roughness ratio (max R − min R)/R₀ × 100% (Eq. 7) | not an input: measured on the mesh; raise σ to raise ρ (see B) | `GS-input.in` (σ) | σ 0.2 → ρ = 90% |
| **c_l**, Legendre coefficients of the covariance (Eq. 5) | power law c_l ∝ l^−ν on l_min…l_max (lines 7–9) (see C) | `GS-input.in` | ν 4, degrees 2–10 |
| **Γ**, correlation angle (Eqs. 5–6) | not an input: follows from ν, l_min, l_max (see C) | `GS-input.in` | ν 4, degrees 2–10 → Γ ≈ 27° |
| **a_l,m, b_l,m**, random coefficients (Eqs. 2–3): one realization | `seed` (line 5) | `GS-input.in` | 1 |
| **m = n + ik**, complex refractive index | `material1 n k 0` | `input.in` | `material1 1.743 0.066 0` |
| solid (homogeneous) particle, no internal structure | third field of `material1` = **0** (internal scatterers off) | `input.in` | `0` |

**A. β and σ.** GS follows Muinonen (1996). Its input σ is the relative
standard deviation of the radius, and it uses β = √ln(1 + σ²), the standard
deviation of ln R, in r = a·exp(s − β²/2). This β matches the paper's text and
Eq. (1). The paper's Eq. (4) as printed, σ² = log(1 + β²), has the two symbols
the other way round. Either way the numbers are almost equal for the values used
here: σ = 0.2 gives β = 0.198, and σ = 0.3 gives β = 0.294.

**B. Roughness exponent n and ratio ρ.** Multiplying the exponent by n,
R₀·exp[n(s − β²/2)], gives exactly the same shape as a standard Gaussian
particle with β replaced by nβ. It differs only by an overall size factor,
which `mesh_scale` sets anyway. So in GS, n is reproduced by raising σ to
σ = √(exp(n²β²) − 1); no separate input is needed. The paper reports ρ rather
than n or β. ρ is a property of the finished mesh, so the practical recipe is
to choose Γ (C) and then raise σ until the mesh has the target ρ.
`docs/render_particles.py` prints Γ and ρ on every particle image.

**C. Correlation angle Γ.** The paper's c_l (Eq. 5, a Gaussian correlation with
all degrees from 0 up) and GS's power law are different functions. Both have a
correlation length ℓ = 1/√(Σ c_l l(l+1)/2), which GS computes internally, and
Γ = 2 arcsin(ℓ/2). Computing ℓ from Eq. (5) returns exactly the Γ that went in
(checked for 7°, 20°, 50° and 90°), so Γ is the common quantity:

| GS settings | Γ | Note |
|---|---|---|
| ν 4, degrees 2–10 (screening particle and gallery) | 27° | |
| ν 4, degrees 10–30 (Danielle's batch particle) | 5.6° | |
| ν 0.5, degrees 2–20 | 7° | the paper's best fit for Rhea and Tethys |
| ν 3, degrees 2–20 | 20° | |
| ν 4, degrees 1–10 | 53° | Γ above 34° needs l_min = 1 |

With l_min = 2, Γ cannot exceed 34°. The same Γ does not mean the same
coefficients, though. The paper's Γ = 7° spectrum peaks near l = 8, with 95% of
the variance by l = 20, while a GS power law always peaks at l_min. An exact
match would need Eq. (5) added to GS as a covariance option; that is a small
change in `src/sirisgaussiansphere.f` and has not been done.

**The paper's best-fit particle in GS** (Γ = 7°, ρ = 80%): σ 0.125, ν 0.5,
degrees 2–20, 40 rows per octant (finer mesh to resolve degree 20). This gives
Γ ≈ 7° and ρ = 81% (78–81% over seeds 1–3):

<img src="img/paper_bestfit_approx_sigma0.125_nu0.5_l2-20_seed1.png" width="320" alt="GS approximation of the paper's best-fit particle">

**Different scattering method.** The paper computes scattering by Gaussian
particles with the Sh-matrix method, an exact wave-optics method in the T-matrix
family. SIRIS uses geometric optics. The shape model is shared, but the results
are only comparable for particles much larger than the wavelength. The paper's
particles (R₀ ≈ 2 µm at λ ≈ 1–3.5 µm, x ≈ 3–13) are in the wave regime.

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
(columns `name, n, k, source`) as a solid particle. The 12 materials and their
red-filter (λ = 0.65 µm) values come from the
[cosmicdust.astro.umd.edu materials table](https://cosmicdust.astro.umd.edu/documentation/materials)
(reproduced from Ivanova et al. 2019). `source` names the original reference
for each one.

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
n, k from the cosmicdust.astro.umd.edu table, which match Danielle's values exactly). Lines are coloured by the absorption index k, from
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
| `screening/run_param_effects.py` | one-shape-parameter-at-a-time runs (pyroxene, 100k rays) in `screening/param_effects/` |
| `docs/plot_param_effects.py` | parameter-effect plots in `docs/img/` and `screening/param_effects/summary.csv` |
