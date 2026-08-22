#!/usr/bin/env python3
"""
Plot the numerical (FFT solver) vs. analytical (isotropic Eshelby) stress
profile through the center of a spherical precipitate, for sigma11 and
sigma22.

Usage:
    python3 plot_stress.py <Sigma.txt> <ana_*.txt> <dx_in_meters> <out_prefix> [case_label]

Sigma.txt columns : j  sigma11  sigma22  sigma33   (numerical, grid index)
ana_*.txt columns : -i  i  Sigma11  Sigma22        (analytical, distance
                                                     from center in grid
                                                     steps, split into the
                                                     left (-i) and right (i)
                                                     halves)
case_label         : optional string used in the plot title, e.g.
                      "Ni matrix / Al precipitate" (defaults to that)
"""
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    if len(sys.argv) not in (5, 6):
        print(__doc__)
        sys.exit(1)

    sigma_path, ana_path, dx_str, out_prefix = sys.argv[1:5]
    case_label = sys.argv[5] if len(sys.argv) == 6 else "Ni matrix / Al precipitate"
    dx = float(dx_str)

    sim = np.loadtxt(sigma_path)
    j, sim_s11, sim_s22 = sim[:, 0], sim[:, 1], sim[:, 2]
    ny = len(j)
    center = ny // 2
    sim_pos_um = (j - center) * dx * 1e6

    ana = np.loadtxt(ana_path)
    neg_i, pos_i, ana_s11, ana_s22 = ana[:, 0], ana[:, 1], ana[:, 2], ana[:, 3]
    ana_pos_um = np.concatenate([neg_i, pos_i]) * dx * 1e6
    ana_s11_full = np.concatenate([ana_s11, ana_s11])
    ana_s22_full = np.concatenate([ana_s22, ana_s22])

    for label, sim_y, ana_y, fname in (
        ("11", sim_s11, ana_s11_full, f"{out_prefix}S11.png"),
        ("22", sim_s22, ana_s22_full, f"{out_prefix}S22.png"),
    ):
        fig, ax = plt.subplots(figsize=(7, 5.5))
        order = np.argsort(sim_pos_um)
        ax.plot(sim_pos_um[order], sim_y[order] / 1e9, "-", lw=2.5, color="#c0392b", label="Simulated (FFT solver)")
        ax.scatter(ana_pos_um, ana_y / 1e9, s=18, facecolors="none", edgecolors="#2c3e50", linewidths=1.2, label="Analytical (Eshelby)")
        ax.set_xlabel("Position from precipitate center (μm)", fontsize=12)
        ax.set_ylabel(f"$\\sigma_{{{label}}}$ (GPa)", fontsize=12)
        ax.set_title(f"Stress $\\sigma_{{{label}}}$: {case_label}", fontsize=13)
        ax.legend(frameon=False, fontsize=10)
        ax.axhline(0, color="grey", lw=0.5)
        fig.tight_layout()
        fig.savefig(fname, dpi=150)
        print(f"wrote {fname}")


if __name__ == "__main__":
    main()
