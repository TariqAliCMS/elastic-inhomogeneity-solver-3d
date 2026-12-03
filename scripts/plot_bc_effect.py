#!/usr/bin/env python3
"""
Effect of the macroscopic boundary condition on the comparison with the
isolated-inclusion (Eshelby) solution.

For each Ni/Al case, plots the radial stress sigma22 through the precipitate
centre for
  - load_mode stress (average stress = 0, traction-free box)   results/ni_al/<case>/
  - load_mode strain (average strain = 0, clamped box)         results/ni_al/fixed_strain/<case>/
  - the analytical Eshelby solution
and prints the interior plateau of each.

Usage:
    python3 plot_bc_effect.py <results/ni_al> <out.png>
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CASES = [("ni_matrix_al_precipitate", "Ni matrix / Al precipitate"),
         ("al_matrix_ni_precipitate", "Al matrix / Ni precipitate")]
DX_UM = 1.0       # grid spacing of the example (1 um)
R0_UM = 24.0      # precipitate radius


def profile(path):
    s = np.loadtxt(path)
    x = (s[:, 0] - len(s) // 2) * DX_UM
    o = np.argsort(x)
    return x[o], s[o, 2] / 1e9


def plateau(x, s22):
    return s22[np.abs(x) < 0.75 * R0_UM].mean()


def main():
    if len(sys.argv) != 3:
        print(__doc__)
        sys.exit(1)
    base, out = sys.argv[1:3]
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4), sharey=True)
    for ax, (case, label) in zip(axes, CASES):
        ana = np.loadtxt(os.path.join(base, case, "ana_stress.txt"))
        xa = np.concatenate([ana[:, 0], ana[:, 1]]) * DX_UM
        sa = np.concatenate([ana[:, 3], ana[:, 3]]) / 1e9
        A = ana[0, 3] / 1e9
        x1, s1 = profile(os.path.join(base, case, "Sigma.txt"))
        x2, s2 = profile(os.path.join(base, "fixed_strain", case, "Sigma.txt"))
        p1, p2 = plateau(x1, s1), plateau(x2, s2)
        ax.plot(x2, s2, "-", lw=2, color="#e67e22",
                label=f"average strain = 0 (clamped): {100 * (p2 - A) / abs(A):+.1f} %")
        ax.plot(x1, s1, "-", lw=2.5, color="#c0392b",
                label=f"average stress = 0 (free): {100 * (p1 - A) / abs(A):+.1f} %")
        o = np.argsort(xa)
        ax.plot(xa[o], sa[o], "o", ms=3.5, mfc="none", color="#2c3e50",
                label=f"Eshelby, isolated sphere: {A:.3f} GPa")
        ax.axvspan(-R0_UM, R0_UM, color="0.94", zorder=0)
        ax.axhline(0, color="grey", lw=0.5)
        ax.set_title(label, fontsize=12)
        ax.set_xlabel("position from precipitate centre (µm)")
        ax.legend(frameon=False, fontsize=8.5, loc="upper center",
                  title="interior plateau vs. Eshelby", title_fontsize=8.5)
        print(f"{label:28s} Eshelby {A:+.4f}  free {p1:+.4f} ({100*(p1-A)/abs(A):+.2f} %)"
              f"  clamped {p2:+.4f} ({100*(p2-A)/abs(A):+.2f} %) GPa")
    axes[0].set_ylabel(r"radial stress $\sigma_{22}$ (GPa)")
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    print("wrote", out)


if __name__ == "__main__":
    main()
