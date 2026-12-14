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
  <img src="https://raw.githubusercontent.com/TariqAliCMS/elastic-inhomogeneity-solver-3d/261d3d70836e1904806004eebbb8a0d510957843/results/ni_al/stress_3d.png" width="400"><br>
  <em>3D cut-away of σ<sub>xx</sub> (the tangential stress of the 1D plot below) around a
  misfitting Al precipitate in a Ni matrix: central 96 µm of the 128 µm box, with one
  octant removed. The precipitate is compressed (blue) and the matrix just outside it is
  stretched (red). Same colour scale as the 2D maps.</em>
</p>

<p align="center">
  <img src="https://raw.githubusercontent.com/TariqAliCMS/elastic-inhomogeneity-solver-3d/261d3d70836e1904806004eebbb8a0d510957843/results/ni_al/line_profiles.png" width="900"><br>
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
  <img src="https://raw.githubusercontent.com/TariqAliCMS/elastic-inhomogeneity-solver-3d/261d3d70836e1904806004eebbb8a0d510957843/results/ni_al/stress_maps_2d.png" width="880"><br>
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

## Code

The source code is not publicly available. This repository contains the results, figures and data only. Access to the code can be requested from the author.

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

## Example: Ni / Al precipitate pair

`results/ni_al/` models a nickel matrix with an aluminum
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
  stress_3d.png                         3D cut-away of sigma_xx
```

Each case folder holds `input_params.txt`, `analytical.c` (the matching Eshelby
calculation), `Sigma.txt` / `ana_stress.txt` (numerical / analytical stress) and
`S11.png` / `S22.png`.

### Radial stress profile

<p align="center">
  <img src="https://raw.githubusercontent.com/TariqAliCMS/elastic-inhomogeneity-solver-3d/261d3d70836e1904806004eebbb8a0d510957843/results/ni_al/radial_profiles.png" width="900"><br>
  <em>Radial stress through the precipitate for each material pair separately, with the
  interior stress and its error: simulation (line) and analytical Eshelby solution (circles).</em>
</p>

## Credits

Tariq Ali, School of Materials Science and Engineering, Kookmin University, Seoul.
