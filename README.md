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

`config/input_params.txt` ships configured for a nickel matrix with an
aluminum precipitate, using single-crystal cubic elastic constants
(Simmons & Wang, *Single Crystal Elastic Constants and Calculated
Aggregate Properties*, 1971):

| | C11 (GPa) | C12 (GPa) | C44 (GPa) |
|---|---|---|---|
| Ni | 246.5 | 147.3 | 124.7 |
| Al | 107.3 | 60.9  | 28.3  |

with a precipitate radius of 24 μm and a misfit strain of 0.01, on a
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
Ni matrix/Al precipitate reaches about -1.39 GPa, vs. about -0.97 GPa for
Al matrix/Ni precipitate - because a stiffer surrounding matrix resists
the misfit more strongly than a softer one does. The interior plateau
matches its isotropic-Eshelby analytical prediction to ~1% for the Ni
matrix case but ~11% for the Al matrix case, and the Al-matrix case also
shows visibly more grid ringing in the plateau. Both are consistent with
the same underlying cause: Ni is a much more anisotropic cubic crystal
than Al (Zener ratio `A = 2*C44/(C11-C12)`: Ni ~= 2.5, Al ~= 1.2), so
whichever run puts Ni's strongly directional elastic response in play
deviates further from the isotropic approximation and is more sensitive
to how the sphere is discretized on the grid.

Outside the precipitate, the two cases behave very differently, and this
is the more interesting result: the **Al-matrix/Ni-precipitate** curve
tracks its analytical prediction closely almost all the way to the domain
edge, while the **Ni-matrix/Al-precipitate** curve diverges substantially
past the interface (even overshooting slightly positive around
r=32-45 um, which the isotropic formula cannot produce). Since the
exterior field is governed mainly by the *matrix* (the precipitate's
influence there is a comparatively weak, localized perturbation), and
Al is nearly isotropic (`A ~= 1.2`) while Ni is strongly anisotropic
(`A ~= 2.5`), this is exactly what the anisotropy argument below predicts:
**the far-field agreement is set by which phase is the matrix, not which
one carries the misfit.**

Several checks ruled out numerical/discretization artifacts as the cause
of the exterior gap:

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
