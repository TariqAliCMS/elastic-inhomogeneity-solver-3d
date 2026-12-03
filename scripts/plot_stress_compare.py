#!/usr/bin/env python3
"""
Overlay two matrix/precipitate cases (e.g. Ni matrix/Al precipitate vs.
Al matrix/Ni precipitate) on the same axes, each with its own simulated
(FFT solver) and analytical (isotropic Eshelby) curve, for direct
comparison of which phase sits where.

Usage:
    python3 plot_stress_compare.py \
        <caseA_dir> <caseA_label> <caseB_dir> <caseB_label> <dx_in_meters> <out_prefix>

Each case dir must contain Sigma.txt and ana_stress.txt (see plot_stress.py
for column formats).
"""
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def load_case(case_dir, dx):
    sim = np.loadtxt(f"{case_dir}/Sigma.txt")
    j, sim_s11, sim_s22 = sim[:, 0], sim[:, 1], sim[:, 2]
    center = len(j) // 2
    sim_pos_um = (j - center) * dx * 1e6

    ana = np.loadtxt(f"{case_dir}/ana_stress.txt")
    neg_i, pos_i, ana_s11, ana_s22 = ana[:, 0], ana[:, 1], ana[:, 2], ana[:, 3]
    ana_pos_um = np.concatenate([neg_i, pos_i]) * dx * 1e6
    ana_s11_full = np.concatenate([ana_s11, ana_s11])
    ana_s22_full = np.concatenate([ana_s22, ana_s22])

    order = np.argsort(sim_pos_um)
    return {
        "sim_pos": sim_pos_um[order], "sim_s11": sim_s11[order], "sim_s22": sim_s22[order],
        "ana_pos": ana_pos_um, "ana_s11": ana_s11_full, "ana_s22": ana_s22_full,
    }


def main():
    if len(sys.argv) != 7:
        print(__doc__)
        sys.exit(1)

    dirA, labelA, dirB, labelB, dx_str, out_prefix = sys.argv[1:7]
    dx = float(dx_str)

    A = load_case(dirA, dx)
    B = load_case(dirB, dx)

    from matplotlib.lines import Line2D
    plt.rcParams.update({"font.size": 13, "axes.linewidth": 1.1})
    cols = ("#c0392b", "#1f3b57")
    names = {"11": "Tangential stress $\\sigma_{11}$", "22": "Radial stress $\\sigma_{22}$"}

    for label, sim_key, ana_key, fname in (
        ("11", "sim_s11", "ana_s11", f"{out_prefix}S11_compare.png"),
        ("22", "sim_s22", "ana_s22", f"{out_prefix}S22_compare.png"),
    ):
        fig, ax = plt.subplots(figsize=(7.2, 5.4))
        R0 = 24.0 * 1e-6 / dx  # precipitate radius in grid units -> um (dx = 1 um)
        ax.axvspan(-R0 * dx * 1e6, R0 * dx * 1e6, color="#eef2f7", zorder=0)
        for case, c in ((A, cols[0]), (B, cols[1])):
            o = np.argsort(case["ana_pos"])
            ax.plot(case["ana_pos"][o][::2], case[ana_key][o][::2] / 1e9, "o", ms=5.5,
                    mfc="white", mec=c, mew=1.3, zorder=3)
            ax.plot(case["sim_pos"], case[sim_key] / 1e9, "-", lw=2.4, color=c, zorder=2)
        ax.axhline(0, color="grey", lw=0.6)
        ax.set_xlim(-64, 64)
        ax.grid(alpha=0.25)
        ax.set_xlabel("distance from centre (µm)")
        ax.set_ylabel(f"$\\sigma_{{{label}}}$ (GPa)")
        ax.set_title(names[label])
        handles = [Line2D([], [], color=cols[0], lw=3, label=labelA),
                   Line2D([], [], color=cols[1], lw=3, label=labelB),
                   Line2D([], [], color="k", lw=2.4, label="simulation"),
                   Line2D([], [], color="k", marker="o", ls="", mfc="white", ms=6,
                          label="Eshelby (analytical)")]
        ax.legend(handles=handles, frameon=False, fontsize=11, ncol=2,
                  loc="upper center", bbox_to_anchor=(0.5, -0.15))
        fig.tight_layout()
        fig.savefig(fname, dpi=300)
        print(f"wrote {fname}")


if __name__ == "__main__":
    main()
