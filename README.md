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
- `results/*/analytical_*.c` are standalone reference implementations of
  the classical isotropic Eshelby solution for a sphere with a
  dilatational eigenstrain, used to sanity-check the numerical solver.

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
scripts/
  plot_stress.py         plots numerical vs. analytical stress profile (S11/S22 PNGs)
results/
  <element(s)>/<hard|soft>/   archived runs: analytical_*.c, ana_*.txt, Sigma.txt, S11.png, S22.png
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
center: columns `j  sigma11  sigma22  sigma33`).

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
homstrain             applied homogeneous strain, 6 Voigt components
fftw_flag             0=ESTIMATE 1=MEASURE 2=PATIENT 3=EXHAUSTIVE
```

## Example: Ni matrix / Al precipitate

`config/input_params.txt` ships configured for a nickel matrix with an
aluminum precipitate, using single-crystal cubic elastic constants
(Simmons & Wang, *Single Crystal Elastic Constants and Calculated
Aggregate Properties*, 1971):

| | C11 (GPa) | C12 (GPa) | C44 (GPa) |
|---|---|---|---|
| Ni (matrix)      | 246.5 | 147.3 | 124.7 |
| Al (precipitate) | 107.3 | 60.9  | 28.3  |

with a precipitate radius of 12 μm and a misfit strain of 0.01, on a
128<sup>3</sup> grid.

To reproduce the comparison plots:

```
make
./elastic_solver
cd results/ni_al
gcc analytical_ni_al.c -lm -o analytical_ni_al && ./analytical_ni_al
cp ../../Sigma.txt .
python3 ../../scripts/plot_stress.py Sigma.txt ana_ni_al.txt 1.0e-6 ""
```

This writes `S11.png` / `S22.png` in `results/ni_al/`, overlaying the FFT
solver's stress profile with the isotropic Eshelby analytical solution
(matrix/precipitate isotropic `E`/`nu` taken as the Voigt-Reuss-Hill
average of the cubic constants above). The plateau stress inside the
precipitate agrees with the analytical solution to within ~2%.

Outside the precipitate the two curves diverge more substantially (the
numerical curve even overshoots slightly positive around r=25-45 um,
something the isotropic formula cannot produce). Two effects contribute:

- Near the interface (r ~ 14-16 um): the analytical model assumes a sharp
  phase boundary, while the numerical solver uses a smooth diffuse
  interface (~3 grid points wide), which smooths/delays the transition.
- Farther out: this is the dominant effect. The analytical formula
  assumes an *isotropic* matrix, but Ni is a strongly anisotropic cubic
  crystal (Zener ratio `A = 2*C44/(C11-C12) ~= 2.5`; the solver's actual
  reference medium, averaged over matrix and precipitate, is still
  `A ~= 2.1`). For an anisotropic matrix the exterior field around a
  dilating inclusion is not a simple monotonic 1/r^3 decay in every
  direction - it has an angular dependence set by the crystal symmetry,
  and the profile here is sliced along a single `<100>`-type grid axis.
  This was confirmed empirically by rerunning the same case on a 192^3
  domain (1.5x larger box, ~3.4x lower volume fraction): if this were a
  periodic-boundary/finite-domain artifact, the gap at a fixed radius
  should have shrunk; it did not change appreciably, ruling that out.
  The interior plateau still agrees well because a sphere's *interior*
  field under pure dilatational eigenstrain is dominated by an
  averaged/hydrostatic response that is far less sensitive to directional
  anisotropy than the exterior field is.

## Other archived cases

`results/<element>/<hard|soft>/` holds earlier validation runs against a
generic isotropic reference phase, for Al, Cu, Ge, Co, Hf and Pt
(`hard` = element is the matrix and the reference phase is the
precipitate; `soft` = the reverse). Some of these (co, hf, pt) include a
full archived numerical run (`Sigma.txt`, `S11.png`, `S22.png`); al/cu/ge
only have the analytical reference calculation, no archived numerical run.
