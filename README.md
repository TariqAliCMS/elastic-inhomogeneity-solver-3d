# 3D Elastic Inhomogeneity Solver

![language](https://img.shields.io/badge/language-C-blue)
![FFTW](https://img.shields.io/badge/FFT-FFTW3%20%2B%20OpenMP-orange)
![validated](https://img.shields.io/badge/validated-Eshelby%20inclusion-success)

A Fourier-spectral (Moulinec–Suquet) solver for the 3D stress field around a
misfitting spherical precipitate in an elastically different matrix, with cubic
elastic constants and periodic boundaries. It is validated against the closed-form
Eshelby solution for an isolated spherical inclusion.

**[`docs/formulation.pdf`](docs/formulation.pdf)** has the full physics and math,
with every equation mapped to the function that implements it.

<p align="center">
  <img src="results/ni_al/boundary_condition_effect.png" width="900"><br>
  <em>Radial stress through a 24 µm precipitate with 1 % misfit (128³ grid). With a
  traction-free cell (red) the solver follows the isolated-inclusion solution (circles)
  inside and outside the precipitate. Fixing the average strain at zero (orange)
  clamps the cell and shifts the whole profile.</em>
</p>

## Results at a glance

| Case | Eshelby (isolated sphere) | Solver, average stress = 0 | Solver, average strain = 0 |
|---|---|---|---|
| Ni matrix / Al precipitate | −1.376 GPa | −1.342 GPa (**+2.5 %**) | −1.408 GPa (−2.3 %) |
| Al matrix / Ni precipitate | −0.876 GPa | −0.889 GPa (**−1.5 %**) | −0.985 GPa (−12.4 %) |

Interior stress plateau, σ₂₂ averaged over |r| < 0.75 R₀. Both cases converge in 25 iterations (~15 s each on 16 cores).

- **The boundary condition must match the analytical problem.** The Eshelby solution is
  for a precipitate in an infinite, unloaded matrix, so the periodic cell must be free
  to expand: **average stress = 0** (`load_mode stress`). It then agrees within
  **2.5 %** for both material pairs, across the whole profile.
- **Fixing the average strain at zero clamps the cell.** The misfit then builds up an
  extra uniform compression. The error reaches 12 % when the stiff Ni precipitate
  expands inside a soft Al matrix.
- **The remaining ≈ 2 % comes from discretisation.** The interface is diffuse (a few grid
  cells) and the cell holds a periodic array of precipitates (volume fraction 2.8 %).
- **A stiffer matrix confines the misfit more.** The interior stress is −1.38 GPa in the
  Ni matrix vs −0.88 GPa in the Al matrix.

## Quick start

```
sudo apt install libfftw3-dev   # one-time, if not already installed
make                             # build
make run                         # run + compare with the analytical solution + plot
make examples                    # regenerate everything in results/ni_al/ (~1 min)
```

`make run` runs the solver on `config/input_params.txt`, computes the
matching Eshelby solution from the same elastic constants
(`scripts/analytical_eshelby.py`), and plots both. It writes `Sigma.txt` (simulated stress),
`ana_stress.txt` (analytical stress) and `S11.png` / `S22.png` to the current directory.

`make clean` removes the build and the `make run` outputs. The archived results in
`results/` are tracked in git and are left alone. `make clean-examples` deletes them
too, and `make examples` rebuilds them.

## How it works

- A precipitate is a sphere of radius `R0`, represented by a smooth field `phi`:
  1 inside, 0 in the matrix, blended over a few grid points at the boundary.
- Matrix and precipitate are both cubic elastic solids
  (`C11m, C12m, C44m` and `C11p, C12p, C44p`).
- The precipitate carries a dilatational eigenstrain `epszero` (the lattice misfit).
- The solver iterates the Moulinec–Suquet "basic scheme" in Fourier space until the
  displacement field converges.
- The macroscopic boundary condition is either a **prescribed average strain**
  (`load_mode strain`, value `homstrain`) or a **prescribed average stress**
  (`load_mode stress`, value `sigappl`). For stress control, the solver finds the
  macroscopic strain that gives that average stress. `sigappl = 0` gives a
  traction-free cell.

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
  analytical_eshelby.py   isotropic Eshelby analytical solution, from any input_params.txt
  plot_stress.py          plot one case: numerical vs. analytical
  plot_stress_compare.py  overlay two cases
  plot_bc_effect.py       average-stress vs average-strain boundary condition
results/
  ni_al/                 the Ni/Al example (see below), its data and plots
makefile
```

## Configuring a run

`./elastic_solver` takes optional arguments,
`./elastic_solver [input_params_file] [output_params_file]`, defaulting
to `config/input_params.txt` / `output_params.txt`. Its output,
`Sigma.txt`, has columns `j  sigma11  sigma22  sigma33  sigma23  sigma13  sigma12`.

To run a different case, copy `config/input_params.txt`, edit it, and
pass the new path as the first argument. It's a fixed-order parameter
file. The label words are for readability only and the parser reads by
position, so don't add, remove, or reorder lines (apart from the optional last line):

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
load_mode       optional: stress | strain  (see below)
```

`load_mode` picks the macroscopic boundary condition:

| `load_mode` | Average strain | Average stress | Use for |
|---|---|---|---|
| `stress` | solved for | = `sigappl` | isolated precipitate (`sigappl` = 0), applied load |
| `strain` | = `homstrain` | whatever results | a cell held at fixed size (e.g. a clamped film) |
| *(line absent)* | as `stress` if any `sigappl` ≠ 0, otherwise as `strain` | | old input files, unchanged behaviour |

## Example: Ni / Al precipitate pair

`config/input_params.txt` and `results/ni_al/` model a nickel matrix with an aluminum
precipitate. They use **isotropic** cubic constants matched to the real Ni/Al
Voigt–Reuss–Hill bulk and shear moduli, with `C44 = (C11 − C12)/2` so the material is
exactly isotropic, as the analytical solution assumes:

| | C11 (GPa) | C12 (GPa) | C44 (GPa) |
|---|---|---|---|
| Ni-equivalent | 295.25 | 122.93 | 86.16 |
| Al-equivalent | 111.22 | 58.94  | 26.14 |

Precipitate radius 24 µm, misfit strain 0.01, 128³ grid with Δx = 1 µm.

```
results/ni_al/
  ni_matrix_al_precipitate/   Ni matrix, Al precipitate   (load_mode stress)
  al_matrix_ni_precipitate/   Al matrix, Ni precipitate   (load_mode stress)
  fixed_strain/<case>/        the same two cases with load_mode strain
  S11_compare.png, S22_compare.png      both cases overlaid
  boundary_condition_effect.png         the figure at the top of this page
```

Each case folder holds `input_params.txt`, `analytical.c` (the matching Eshelby
calculation), `Sigma.txt` / `ana_stress.txt` (numerical / analytical stress) and
`S11.png` / `S22.png`.

<p align="center">
  <img src="results/ni_al/S11_compare.png" width="440">
  <img src="results/ni_al/S22_compare.png" width="440"><br>
  <em>Tangential (σ₁₁) and radial (σ₂₂) stress for both cases, traction-free cell.</em>
</p>

To run one case by hand:

```
./elastic_solver results/ni_al/al_matrix_ni_precipitate/input_params.txt out_params.txt
python3 scripts/analytical_eshelby.py results/ni_al/al_matrix_ni_precipitate/input_params.txt ana_stress.txt
python3 scripts/plot_stress.py Sigma.txt ana_stress.txt 1.0e-6 "" "Al matrix / Ni precipitate"
```

## Credits

Tariq Ali, Computational Materials Science (CMS) Lab, School of Materials Science and
Engineering, Kookmin University, Seoul.
