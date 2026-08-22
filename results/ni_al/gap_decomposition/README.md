# Gap decomposition: anisotropy vs. periodic-array effect

`results/ni_al/{ni_matrix_al_precipitate,al_matrix_ni_precipitate}`
originally used the real, anisotropic Ni/Al single-crystal elastic
constants, and showed a persistent gap against the isotropic Eshelby
analytical solution, worse far from the precipitate than near it. This
investigation isolates *why*, with controlled experiments rather than
inference by elimination - and the result (anisotropy is the dominant
cause) is why those two folders now use the isotropic-equivalent
constants derived here as their main example instead.

## Method

For each matrix/precipitate assignment, the real cubic elastic constants
were replaced by an **isotropic-equivalent** set: same bulk modulus `K` and
shear modulus `G` (the same Voigt-Reuss-Hill average used for the
analytical comparison), but with `C44` set to exactly `(C11-C12)/2` -
i.e. the Zener anisotropy ratio forced to 1.0 (perfectly isotropic) - via

```
C11 = K + 4G/3
C12 = K - 2G/3
C44 = G
```

This isotropic-equivalent material was then run twice: once at the same
volume fraction as the original (real-constants) case
(`isotropic_vf2.8pct/`, 128^3 grid, R0=24um), and once on a larger domain
(`isotropic_vf0.98pct/`, 192^3 grid, same R0, so a lower volume fraction)
to separate a periodic-array/volume-fraction effect from the anisotropy
effect. Everything else (grid, `ppt_size`, `epszero`, interface width) is
unchanged. The run with the real, anisotropic Ni/Al constants (what
`results/ni_al/{ni,al}_matrix_*` used before the main example switched to
the isotropic-equivalent constants) is preserved here as
`original_anisotropic/`, so this comparison stays reproducible even
though the main example folders now contain the isotropic-equivalent
run instead.

## Result

`S11_ni_matrix.png` / `S22_ni_matrix.png` and `S11_al_matrix.png` /
`S22_al_matrix.png` overlay all three runs (original, isotropic at the
same volume fraction, isotropic at lower volume fraction) against the
analytical curve.

**Ni matrix / Al precipitate** (Ni is strongly anisotropic, Zener ratio
~2.5): isotropizing has a large effect - the tangential stress peak moves
from 0.32 GPa at r~32um (original) to 0.56 GPa at r~25um (isotropic),
much closer to the analytical 0.61 GPa at r=R0=24um, and the spurious
positive overshoot in the far-field radial stress disappears entirely.
Combined with the larger-domain run, the sim-vs-analytical gap shrinks by
70-95% at nearly every sampled radius.

**Al matrix / Ni precipitate** (Al is already nearly isotropic, Zener
ratio ~1.2): isotropizing changes almost nothing - all three curves sit
close together and close to analytical throughout, because there wasn't
much anisotropy to remove in the first place.

This contrast is itself strong evidence for the explanation: the effect of
forcing isotropy tracks how anisotropic the real material actually is, in
both cases, rather than behaving like a generic numerical artifact that
would be roughly the same size in both.

The volume-fraction effect (isotropic small vs. large domain) is present,
and roughly the same size, in *both* cases - consistent with it being an
independent, secondary cause (a real periodic-array/homogenization
correction, documented since Rayleigh 1892 for periodic sphere arrays)
that happens to be much smaller than the anisotropy effect when the
anisotropy effect is large (Ni matrix), and so is only clearly visible on
its own when anisotropy is weak (Al matrix) or removed entirely.

## Reproducing

```
cd results/ni_al/gap_decomposition
python3 ../../../scripts/plot_gap_decomposition.py \
    "Ni matrix / Al precipitate" \
    ni_matrix/original_anisotropic/Sigma.txt \
    ni_matrix/isotropic_vf2.8pct/Sigma.txt \
    ni_matrix/isotropic_vf0.98pct/Sigma.txt \
    ni_matrix/original_anisotropic/ana_stress.txt \
    1.0e-6 ""
```

To regenerate the isotropic runs themselves:
```
./elastic_solver results/ni_al/gap_decomposition/ni_matrix/isotropic_vf2.8pct/input_params.txt /tmp/out.txt
```
(run from the repo root; each `input_params.txt` here is self-contained).
