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
  <img src="https://raw.githubusercontent.com/TariqAliCMS/elastic-inhomogeneity-solver-3d/a9733cd53e57c0e13fcca0265017271c80c87af0/results/ni_al/von_mises_3d.png" width="400"><br>
  <em>3D cut-away of the von Mises stress around a misfitting Al precipitate (blue) in a
  Ni matrix: central 96 µm of the 128 µm box, with one octant removed. The matrix is
  most heavily stressed (red) in a shell around the precipitate. Same colour scale as the
  σ maps below; the precipitate is drawn in its σ<sub>xx</sub> colour.</em>
</p>

<p align="center">
  <img src="https://raw.githubusercontent.com/TariqAliCMS/elastic-inhomogeneity-solver-3d/df0178d0c7099c2c2cce8bd960a7a3823d9460b8/results/ni_al/line_profiles.png" width="900"><br>
  <em>Tangential (left) and radial (right) stress through a 24 µm spherical precipitate
  with 1 % misfit (128³ grid), for both material pairs, plotted along the y axis through
  the precipitate centre (x = 0, z = 0; the green line in the maps below). The simulation
  (lines) matches the analytical Eshelby solution (circles) inside and outside the
  precipitate.</em>
</p>

## Results at a glance

| Case | Interior stress, Eshelby | Interior stress, simulation | Error |
|---|---|---|---|
| Ni matrix / Al precipitate | −1.376 GPa | −1.342 GPa | **2.5 %** |
| Al matrix / Ni precipitate | −0.876 GPa | −0.889 GPa | **1.5 %** |

Each case converges in 25 iterations, about 15 s on 16 cores.

- **The simulation matches the analytical solution within 2.5 %**, both inside the
  precipitate and in the surrounding matrix.
- **A stiffer matrix confines the misfit more.** The precipitate is compressed to
  −1.38 GPa in the Ni matrix, but only −0.88 GPa in the softer Al matrix.
- **The small remaining difference comes from the grid.** The precipitate boundary is
  spread over a few grid cells, and the periodic box holds an array of precipitates
  rather than a single one.

What the stress components at the top show:

- **Inside the precipitate**, both components are equal and constant. The precipitate is
  squeezed equally in every direction (uniform pressure), because it is 1 % too large
  for the hole it sits in.
- **Radial stress (right)** stays compressive in the matrix and fades with distance as
  (R/r)³. At about 2.5 radii it is almost zero.
- **Tangential stress (left)** flips to **tension** just outside the precipitate. The
  expanding precipitate stretches the surrounding matrix like the skin of a balloon.
  This tension peaks at the interface (+0.6 GPa in the Ni matrix), where yielding or
  cracking would start.
- In both components the simulation (lines) follows the analytical solution (circles).

## Stress field in 2D

<p align="center">
  <img src="https://raw.githubusercontent.com/TariqAliCMS/elastic-inhomogeneity-solver-3d/a9733cd53e57c0e13fcca0265017271c80c87af0/results/ni_al/stress_maps_2d.png" width="880"><br>
  <em>Stress on the mid-plane (z = 0) through the precipitate centre (dashed circle) for
  both material pairs. The green line (x = 0, top left) is where the 1D profiles above are taken:
  along it σ<sub>xx</sub> is the tangential and σ<sub>yy</sub> the radial stress.</em>
</p>

- **σ<sub>xx</sub> (left)** is compressive inside the precipitate. In the matrix it is
  compressive along x and tensile along y: the same balloon-skin tension as in the line
  profiles, now seen as two lobes.
- **σ<sub>yy</sub> (middle)** is the same pattern turned by 90°: tensile along x and
  compressive along y in the matrix, as expected for a spherical precipitate.
- **von Mises stress (right)**, on the same colour scale, is zero inside the precipitate (pure pressure; drawn in its σ<sub>xx</sub> colour) and peaks
  in a thin shell just outside the interface. That shell is where the matrix would
  yield first.

## Quick start

```
sudo apt install libfftw3-dev   # one-time, if not already installed
make                             # build
make run                         # run + compare with the analytical solution + plot
make examples                    # regenerate everything in results/ni_al/ (~1 min)
make fields                      # 2D and 3D stress-field figures (needs pyvista)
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
  elastic_solver.c       the FFT iteration + final stress -> Sigma.txt, stress_field.bin
config/
  input_params.txt       run parameters
docs/
  formulation.tex/.pdf   full physics/method writeup + code map + validation
scripts/
  analytical_eshelby.py   isotropic Eshelby analytical solution, from any input_params.txt
  plot_stress.py          plot one case: numerical vs. analytical
  plot_stress_compare.py  both stress components for two cases
  plot_main_figure.py     the figure at the top of this page
  plot_fields_2d.py       mid-plane stress maps (needs stress_field.bin)
  plot_field_3d.py        3D cut-away view of one stress component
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
| `stress` | solved for | = `sigappl` | isolated precipitate (`sigappl` = 0, the examples), applied load |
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
  line_profiles.png                     both stress components, both cases (top of this page)
  radial_profiles.png                   radial stress profile
  stress_maps_2d.png                    mid-plane stress maps, both cases
  von_mises_3d.png                      3D cut-away of the von Mises stress
```

Each case folder holds `input_params.txt`, `analytical.c` (the matching Eshelby
calculation), `Sigma.txt` / `ana_stress.txt` (numerical / analytical stress) and
`S11.png` / `S22.png`.

### Radial stress profile

<p align="center">
  <img src="https://raw.githubusercontent.com/TariqAliCMS/elastic-inhomogeneity-solver-3d/df0178d0c7099c2c2cce8bd960a7a3823d9460b8/results/ni_al/radial_profiles.png" width="900"><br>
  <em>Radial stress through the precipitate for each material pair separately, with the
  interior stress and its error: simulation (line) and analytical Eshelby solution (circles).</em>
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
