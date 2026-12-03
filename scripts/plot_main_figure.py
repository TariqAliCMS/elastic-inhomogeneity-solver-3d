#!/usr/bin/env python3
"""
Main validation figure: radial stress through the precipitate centre,
simulation vs. the Eshelby solution, for both Ni/Al cases.

Usage:
    python3 plot_main_figure.py <results/ni_al> <out.png>
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CASES = [("ni_matrix_al_precipitate", "Ni matrix, Al precipitate"),
         ("al_matrix_ni_precipitate", "Al matrix, Ni precipitate")]
DX_UM, R0_UM = 1.0, 24.0

plt.rcParams.update({"font.size": 13, "axes.linewidth": 1.1,
                     "xtick.major.width": 1.1, "ytick.major.width": 1.1})


def main():
    if len(sys.argv) != 3:
        print(__doc__)
        sys.exit(1)
    base, out = sys.argv[1:3]
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.6), sharey=True)
    for ax, (case, label) in zip(axes, CASES):
        sim = np.loadtxt(os.path.join(base, case, "Sigma.txt"))
        x = (sim[:, 0] - len(sim) // 2) * DX_UM
        o = np.argsort(x)
        x, s = x[o], sim[o, 2] / 1e9
        ana = np.loadtxt(os.path.join(base, case, "ana_stress.txt"))
        xa = np.concatenate([ana[:, 0], ana[:, 1]]) * DX_UM
        sa = np.concatenate([ana[:, 3], ana[:, 3]]) / 1e9
        oa = np.argsort(xa)
        A = ana[0, 3] / 1e9
        err = 100 * (s[np.abs(x) < 0.75 * R0_UM].mean() - A) / abs(A)

        ax.axvspan(-R0_UM, R0_UM, color="#eef2f7", zorder=0)
        ax.text(0, -0.08, "precipitate", ha="center", va="top", fontsize=11, color="#5b6b7f")
        ax.plot(xa[oa][::2], sa[oa][::2], "o", ms=6, mfc="white", mec="#1f3b57",
                mew=1.4, label="Eshelby (analytical)", zorder=3)
        ax.plot(x, s, "-", lw=2.6, color="#c0392b", label="Simulation (FFT)", zorder=2)
        ax.set_title(f"{label}\ninterior: {A:.2f} GPa, error {abs(err):.1f} %", fontsize=13)
        ax.set_xlabel("distance from centre (µm)")
        ax.set_xlim(-64, 64)
        ax.grid(alpha=0.25)
    axes[0].set_ylabel("radial stress (GPa)")
    axes[1].legend(frameon=False, loc="lower center", fontsize=12)
    fig.tight_layout()
    fig.savefig(out, dpi=300)
    print("wrote", out)


if __name__ == "__main__":
    main()
