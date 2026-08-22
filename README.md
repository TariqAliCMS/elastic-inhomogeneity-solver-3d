# 3D Elastic Inhomogeneity Solver

A Fourier-spectral (Moulinec-Suquet) solver for the elastic stress and
strain field around a spherical precipitate with cubic elastic
anisotropy and a lattice-misfit eigenstrain, embedded in a periodic
matrix. Validated against the closed-form isotropic Eshelby solution for
a spherical inclusion.

**See [`docs/formulation.pdf`](docs/formulation.pdf) for the full physics
and math, with every equation matched to the function that implements it.**

This repository originally also contained an unfinished phase-field
(Cahn-Hilliard spinodal decomposition) and crystal-plasticity extension.
That code was never wired into the compiled binary, so it has been
removed; what remains is only the elastic-inhomogeneity solver.

## Quick start

```
sudo apt install libfftw3-dev   # one-time, if not already installed
make                             # build
./elastic_solver                 # run - uses config/input_params.txt
```

That's it - this writes `Sigma.txt` (the stress profile through the
precipitate center) in the current directory.

`make clean` removes the binary, object files, and every regenerated
output: `Sigma.txt`, `init.txt`, `disp.txt`, `output_params.txt` here,
*and* the `Sigma.txt`/`ana_stress.txt`/`output_params.txt`/`S11.png`/
`S22.png` in `results/ni_al/` from the example below (source and config
files - `analytical.c`, `input_params.txt` - are left alone). So
`make clean && make run` gives a fully fresh build and a fresh result in
one step (`make run` builds first if needed, then runs the solver), and
`make clean && make examples` does the same for the full Ni/Al example
below - rerunning the solver and analytical program for both cases and
regenerating every plot.

To also plot the result against the analytical solution:

```
cd results/ni_al/ni_matrix_al_precipitate
gcc analytical.c -lm -o analytical && ./analytical && rm analytical
cp ../../../Sigma.txt .
python3 ../../../scripts/plot_stress.py Sigma.txt ana_stress.txt 1.0e-6 "" "Ni matrix / Al precipitate"
```

This writes `S11.png` and `S22.png` in that folder, each comparing the
solver's result against the analytical curve. See
[Example: Ni / Al precipitate pair](#example-ni--al-precipitate-pair)
below for what these mean, and further down for how to change the
material, precipitate size, or loading.

## How it works

- A precipitate is a sphere of radius `R0`, represented by a smooth
  (not sharp) field `phi`: 1 inside, 0 in the matrix, blended over a
  few grid points at the boundary.
- Matrix and precipitate are both cubic elastic solids
  (`C11m,C12m,C44m` and `C11p,C12p,C44p`).
- The precipitate carries a dilatational eigenstrain `epszero` (the
  matrix/precipitate lattice misfit).
- The solver iterates a Fourier-space update (the Moulinec-Suquet
  "basic scheme") until the displacement field converges.
- Loading can be strain-controlled (`hom_strain_v`, applied directly) or
  stress-controlled (`sigappl_v`, a target average stress - the solver
  then solves for the macroscopic strain that produces it).

## Repository layout

```
src/                     solver source
  main.c                 driver: reads input, builds FFTW plans, runs the solve
  globals.h / globals.c  shared state (grid, elastic constants, field arrays)
  read_input.c           parses config/input_params.txt
  init_microstructure.c  builds the spherical precipitate field
  init_displacement.c    initial displacement guess
  elastic_solver.c       the FFT iteration + final stress -> Sigma.txt
config/
  input_params.txt       run parameters
docs/
  formulation.tex/.pdf   full physics/method writeup + code map + validation
scripts/
  plot_stress.py          plot one case: numerical vs. analytical
  plot_stress_compare.py  overlay two cases
results/
  ni_al/                 the Ni/Al example (see below) and its plots
makefile
```

## Configuring a run

`./elastic_solver` takes optional arguments,
`./elastic_solver [input_params_file] [output_params_file]`, defaulting
to `config/input_params.txt` / `output_params.txt`. Its output,
`Sigma.txt`, has columns `j  sigma11  sigma22  sigma33  sigma23  sigma13  sigma12`.

To run a different case, copy `config/input_params.txt`, edit it, and
pass the new path as the first argument. It's a fixed-order parameter
file - the label words are for readability only, the parser reads by
position, so don't add, remove, or reorder lines:

```
nx ny nz        grid size
dx dy dz        grid spacing (m)
ppt_size        precipitate radius (m)
C11m C12m C44m  matrix cubic elastic constants (Pa)
C11p C12p C44p  precipitate cubic elastic constants (Pa)
epszero         dilatational eigenstrain (misfit strain)
sigappl         target average stress, 6 Voigt components (Pa) - all
                zero to use homstrain directly instead
homstrain       applied macroscopic strain, 6 Voigt components
fftw_flag       0=ESTIMATE 1=MEASURE 2=PATIENT 3=EXHAUSTIVE
```

## Example: Ni / Al precipitate pair

`config/input_params.txt` and `results/ni_al/` model a nickel matrix with
an aluminum precipitate, using **isotropic** cubic elastic constants
matched to the real Ni/Al Voigt-Reuss-Hill averages (same bulk/shear
modulus `K`, `G`, but `C44 = (C11-C12)/2` so the material is exactly
isotropic):

| | C11 (GPa) | C12 (GPa) | C44 (GPa) |
|---|---|---|---|
| Ni-equivalent | 295.25 | 122.93 | 86.16 |
| Al-equivalent | 111.22 | 58.94  | 26.14 |

Isotropic constants are used deliberately, so the numerical solver's
material matches the assumption of the analytical comparison exactly.

Precipitate radius 24 μm, misfit strain 0.01, 128<sup>3</sup> grid.
`results/ni_al/` has both matrix/precipitate assignments:

- `ni_matrix_al_precipitate/` - Ni-equivalent matrix, Al-equivalent precipitate
- `al_matrix_ni_precipitate/` - Al-equivalent matrix, Ni-equivalent precipitate

Each folder is self-contained: `input_params.txt` (solver config),
`analytical.c` (the matching isotropic Eshelby reference calculation),
`Sigma.txt` / `ana_stress.txt` (numerical / analytical output), and
`S11.png` / `S22.png` (comparison plots).

**Results:** the stress plateau inside the precipitate is much deeper
when the stiffer phase is the matrix - about -1.41 GPa for the Ni matrix
case vs. -0.98 GPa for the Al matrix case - because a stiffer surrounding
matrix resists the misfit more strongly than a softer one does. Both
match their analytical prediction closely near and inside the
precipitate; a small residual gap remains farther out, from the solver
modeling a periodic array of precipitates rather than a single isolated
one.

`make examples` regenerates every file below in one step (both cases plus
the overlay plots). To do it by hand instead, for the other case (after
`make`, as in Quick start):

```
./elastic_solver results/ni_al/al_matrix_ni_precipitate/input_params.txt results/ni_al/al_matrix_ni_precipitate/output_params.txt
cd results/ni_al/al_matrix_ni_precipitate
gcc analytical.c -lm -o analytical && ./analytical && rm analytical
cp ../../../Sigma.txt .
python3 ../../../scripts/plot_stress.py Sigma.txt ana_stress.txt 1.0e-6 "" "Al matrix / Ni precipitate"
```

To overlay both cases (`results/ni_al/S11_compare.png` / `S22_compare.png`):

```
cd results/ni_al
python3 ../../scripts/plot_stress_compare.py \
    ni_matrix_al_precipitate "Ni matrix / Al precipitate" \
    al_matrix_ni_precipitate "Al matrix / Ni precipitate" \
    1.0e-6 ""
```
