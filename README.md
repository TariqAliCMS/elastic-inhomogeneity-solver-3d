# 3D Elastic Inhomogeneity Solver

A Fourier-spectral (Moulinec-Suquet iterative FFT) solver for the elastic
stress/strain field around a single spherical precipitate with cubic
elastic anisotropy, embedded in an infinite periodic matrix, subjected to
a dilatational eigenstrain (lattice misfit). Results are validated against
the closed-form isotropic Eshelby solution for a spherical inclusion.

This repository originally also contained an unfinished phase-field
(Cahn-Hilliard spinodal decomposition) and crystal-plasticity extension;
that code was never wired into the compiled binary and has been removed.
What remains is exactly the elastic-inhomogeneity solver path.

**See [`docs/formulation.pdf`](docs/formulation.pdf) for the complete
formulation** - every equation, matched to the exact function that
implements it, plus the validation results below.

## Physics / method

- A single precipitate is represented by a smooth (tanh-profile) order
  parameter field `phi` (1 inside the precipitate, 0 in the matrix,
  smoothly blended across a ~3-grid-point interface).
- Both matrix and precipitate are cubic elastic solids, described by three
  independent constants each: `C11m, C12m, C44m` (matrix) and
  `C11p, C12p, C44p` (precipitate).
- The precipitate carries a dilatational eigenstrain `epszero` (the
  matrix/precipitate lattice misfit).
- The solver uses the "basic scheme" FFT iteration (Moulinec & Suquet):
  a homogeneous reference medium (`Chom = average(matrix, precipitate)`)
  is used to build a Green's operator in Fourier space; the local
  contrast (`Chet = 0.5*(precipitate - matrix)`) drives a polarization
  stress that is iterated to self-consistency (displacement converges to
  `TOLERANCE = 1e-15`).
- `results/ni_al/*/analytical.c` are standalone reference implementations
  of the classical isotropic Eshelby solution for a sphere with a
  dilatational eigenstrain, used to sanity-check the numerical solver.
- The macroscopic loading can be either strain-controlled (`hom_strain_v`,
  prescribed directly) or stress-controlled (`sigappl_v`, a target average
  stress - the solver then solves for the macroscopic strain that produces
  it via the homogenized stiffness of the microstructure; see
  `docs/formulation.pdf` Section 4 for the full derivation).

## Repository layout

```
src/                    solver source
  main.c                driver: reads input, builds FFTW plans, runs the solve
  globals.h / globals.c shared state (grid, elastic constants, field arrays)
  read_input.c          parses config/input_params.txt
  init_microstructure.c builds the spherical precipitate field + Chom/Chet
  init_displacement.c   homogeneous-medium initial displacement guess
  elastic_solver.c       the FFT iteration + final stress evaluation -> Sigma.txt
config/
  input_params.txt      run parameters (grid, elastic constants, misfit strain...)
docs/
  formulation.tex/.pdf   full formulation - physics, FFT scheme, stress-control
                          derivation, code map, validation results
scripts/
  plot_stress.py              plots one case: numerical vs. analytical (S11/S22 PNGs)
  plot_stress_compare.py      overlays two cases on the same axes
  plot_gap_decomposition.py   overlays original/isotropic-equivalent/lower-vf runs
results/
  ni_al/ni_matrix_al_precipitate/  Ni matrix, Al precipitate: input_params.txt,
                                    analytical.c, Sigma.txt, ana_stress.txt, S11/S22.png
  ni_al/al_matrix_ni_precipitate/  same, with matrix/precipitate swapped
  ni_al/S11_compare.png, S22_compare.png   both cases overlaid
  ni_al/gap_decomposition/     isotropic-equivalent re-runs isolating the
                                anisotropy vs. volume-fraction contributions
                                to the sim-vs-analytical gap (see its README.md)
makefile
```

## Building

Requires `gcc`, `libfftw3-dev`, and OpenMP support (all standard on
Debian/Ubuntu: `sudo apt install libfftw3-dev`).

```
make
```

produces the `elastic_solver` binary.

## Running

```
./elastic_solver [input_params_file] [output_params_file]
```

Defaults to `config/input_params.txt` / `output_params.txt`. Writes
`init.txt` (precipitate shape slice), `disp.txt` (initial displacement
slice) and `Sigma.txt` (converged stress slice through the precipitate
center: columns `j  sigma11  sigma22  sigma33  sigma23  sigma13  sigma12`).

`config/input_params.txt` is a fixed-order, whitespace-separated parameter
file (the label words are for readability only - the parser reads by
position, so don't add or remove lines):

```
nx ny nz            grid size
dx dy dz             grid spacing (m)
ppt_size             precipitate radius (m)
C11m C12m C44m       matrix cubic elastic constants (Pa)
C11p C12p C44p       precipitate cubic elastic constants (Pa)
epszero              dilatational eigenstrain (misfit strain)
sigappl              target macroscopic (average) stress, 6 Voigt
                      components (Pa) - leave all-zero to use homstrain
                      directly; if any component is nonzero, the solver
                      solves for the macroscopic strain that produces this
                      average stress instead, self-consistently every
                      iteration (see docs/formulation.pdf Section 4)
homstrain             applied homogeneous strain, 6 Voigt components -
                      used directly unless overridden by sigappl above
fftw_flag             0=ESTIMATE 1=MEASURE 2=PATIENT 3=EXHAUSTIVE
```

## Example: Ni / Al superalloy pair, both ways round

`config/input_params.txt` ships configured for a nickel-equivalent matrix
with an aluminum-equivalent precipitate, using **isotropic-equivalent**
cubic elastic constants - the same bulk/shear modulus (`K`, `G`) as the
Voigt-Reuss-Hill average of the real Ni/Al single-crystal constants
(Simmons & Wang, *Single Crystal Elastic Constants and Calculated
Aggregate Properties*, 1971), but with `C44` set to exactly
`(C11-C12)/2` so the Zener anisotropy ratio is exactly 1 (perfectly
isotropic):

| | C11 (GPa) | C12 (GPa) | C44 (GPa) |
|---|---|---|---|
| Ni-equivalent | 295.25 | 122.93 | 86.16 |
| Al-equivalent | 111.22 | 58.94  | 26.14 |

This is a deliberate choice, not the real Ni/Al single-crystal constants
(`C11=246.5, C12=147.3, C44=124.7` for Ni; `C11=107.3, C12=60.9, C44=28.3`
for Al) - using the isotropic-equivalent constants makes the numerical
solver's material match the isotropic Eshelby analytical comparison's
assumption *exactly*, rather than approximately. An earlier version of
this example used the real, anisotropic constants directly; that
comparison showed a large exterior gap, which the investigation in
`results/ni_al/gap_decomposition/` traced specifically to Ni's cubic
anisotropy (see below) rather than any bug or numerical artifact - hence
switching the main example to the isotropic-equivalent constants here.

With a precipitate radius of 24 μm and a misfit strain of 0.01, on a
128<sup>3</sup> grid (volume fraction ~2.8%). `results/ni_al/` holds two runs of this pair with the
matrix/precipitate roles swapped, both checked against the same isotropic
Eshelby closed form (`analytical.c` in each folder, alpha=matrix,
beta=precipitate):

- `results/ni_al/ni_matrix_al_precipitate/` - Ni matrix, Al precipitate
- `results/ni_al/al_matrix_ni_precipitate/` - Al matrix, Ni precipitate

Each folder is self-contained: `input_params.txt` (solver config),
`analytical.c` (the matching isotropic reference calculation),
`Sigma.txt`/`ana_stress.txt` (numerical/analytical output) and `S11.png`/
`S22.png` (comparison plots). To reproduce one:

```
make
./elastic_solver results/ni_al/<case>/input_params.txt results/ni_al/<case>/output_params.txt
cd results/ni_al/<case>
gcc analytical.c -lm -o analytical && ./analytical && rm analytical
cp ../../../Sigma.txt .
python3 ../../../scripts/plot_stress.py Sigma.txt ana_stress.txt 1.0e-6 "" "<case label>"
```

`scripts/plot_stress_compare.py` overlays both cases on the same axes
(`results/ni_al/S11_compare.png` / `S22_compare.png`):

```
cd results/ni_al
python3 ../../scripts/plot_stress_compare.py \
    ni_matrix_al_precipitate "Ni matrix / Al precipitate" \
    al_matrix_ni_precipitate "Al matrix / Ni precipitate" \
    1.0e-6 ""
```

**Result:** for the same 1% eigenstrain, the stress plateau inside the
precipitate is much deeper when the *stiffer* phase is the matrix -
Ni-equiv matrix/Al-equiv precipitate reaches about -1.41 GPa, vs. about
-0.98 GPa for Al-equiv matrix/Ni-equiv precipitate - because a stiffer
surrounding matrix resists the misfit more strongly than a softer one
does. The interior plateau matches its isotropic-Eshelby analytical
prediction to ~2.3% for the Ni-equiv matrix case and ~12.4% for the
Al-equiv matrix case.

**These interior percentages are not obviously better than the real,
anisotropic Ni/Al constants gave (~1.1% and ~11%, respectively) - at this
volume fraction (2.8%), that's expected, not a sign the switch to
isotropic constants failed.** `results/ni_al/gap_decomposition/` shows
the interior mismatch at this volume fraction is dominated by a periodic-
array effect that exists regardless of anisotropy (the FFT solver solves
a periodic array of precipitates, not a truly isolated one, and the two
have different exact interior stress even for isotropic material); with
the real anisotropic constants, that effect happened to partly cancel a
separate, unrelated anisotropy-driven interior error, coincidentally
producing a better-looking number without indicating better physics. What
*is* unambiguously improved by switching to isotropic constants is the
**exterior/far-field behavior**: with the real Ni constants, the
Ni-matrix/Al-precipitate case overshot slightly *positive* around
r=32-45 um outside the precipitate - something the isotropic analytical
formula can never produce - and that overshoot is now completely gone in
both cases (see `S22.png` in each folder). The residual interior gap
shrinks to ~0.3% for the Ni-equiv matrix case if the domain is enlarged to
lower the volume fraction (`results/ni_al/gap_decomposition/ni_matrix/isotropic_vf0.98pct/`),
confirming it really is a volume-fraction effect rather than a limitation
of the isotropic-equivalent approach itself.

The checks below (run against the real, anisotropic Ni/Al constants, when
that was still the main example) are what identified anisotropy as the
cause of the exterior gap in the first place, and motivated switching the
main example to isotropic-equivalent constants:

- Rerunning the Ni-matrix case on a 192^3 domain (1.5x larger box,
  ~3.4x lower volume fraction): if this were a periodic-boundary/finite-
  domain artifact, the gap at a fixed radius should have shrunk; it did
  not change appreciably.
- Rerunning at R0=24 um instead of 12 um: the gap at a fixed *absolute*
  distance changed, but at a fixed distance *normalized by R0* (r/R0) it
  is essentially unchanged (e.g. at r/R0=1.33, the gap was 0.164 GPa at
  R0=12 um and 0.159 GPa at R0=24 um).
- Sharpening the diffuse interface from 3 grid points wide down to 1
  (`delta` in `init_microstructure.c`) changed the near-boundary peak
  height by less than 1% (0.318 -> 0.321 GPa) and the far field not at
  all - so the diffuse interface isn't the cause either, even near the
  boundary.

### Gap decomposition: isolating anisotropy directly

Rather than rely only on elimination, `results/ni_al/gap_decomposition/`
runs a direct test: replace the real cubic elastic constants with an
**isotropic-equivalent** set (same `K` and `G`, but `C44` forced to
`(C11-C12)/2` so the Zener ratio is exactly 1) and rerun, first at the
same volume fraction, then at a larger domain (lower volume fraction) to
separate a periodic-array effect from the anisotropy effect. See that
folder's README for the full writeup; summary:

- **Ni matrix / Al precipitate** (Ni is strongly anisotropic, ratio
  ~2.5): isotropizing closes most of the gap. The tangential stress peak
  moves from 0.32 GPa at r~32um to 0.56 GPa at r~25um (analytical:
  0.61 GPa at r=R0=24um), and the spurious positive overshoot in the
  far-field radial stress disappears entirely. Combined with the
  larger-domain run, the sim-vs-analytical gap shrinks 70-95% at nearly
  every sampled radius, and the interior plateau error drops from 1.09%
  to 0.26%.
- **Al matrix / Ni precipitate** (Al is already nearly isotropic, ratio
  ~1.2): isotropizing changes almost nothing, because there wasn't much
  anisotropy to remove in the first place.

That contrast - the correction matters a lot for the strongly anisotropic
matrix and barely at all for the nearly-isotropic one - is itself strong
evidence: a generic numerical artifact wouldn't track how anisotropic the
real material happens to be. What's left over after isotropizing is a
smaller, roughly matrix-independent volume-fraction effect (interior
plateau moves further toward the analytical value as volume fraction
drops, in both cases), consistent with the well known periodic-array
correction in homogenization theory (documented since Rayleigh 1892 for
periodic sphere arrays) rather than anything specific to this solver.

See `results/ni_al/gap_decomposition/S11_ni_matrix.png` /
`S22_ni_matrix.png` and `S11_al_matrix.png` / `S22_al_matrix.png` for the
overlaid comparison plots.
