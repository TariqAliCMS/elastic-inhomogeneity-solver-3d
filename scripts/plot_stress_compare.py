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

    colors = {"A_sim": "#c0392b", "A_ana": "#e8a598", "B_sim": "#2c3e50", "B_ana": "#8fa8bf"}

    for label, sim_key, ana_key, fname in (
        ("11", "sim_s11", "ana_s11", f"{out_prefix}S11_compare.png"),
        ("22", "sim_s22", "ana_s22", f"{out_prefix}S22_compare.png"),
    ):
        fig, ax = plt.subplots(figsize=(7.5, 6))
        ax.plot(A["sim_pos"], A[sim_key] / 1e9, "-", lw=2.5, color=colors["A_sim"], label=f"{labelA} (simulated)")
        ax.scatter(A["ana_pos"], A[ana_key] / 1e9, s=14, facecolors="none", edgecolors=colors["A_sim"], linewidths=1.0, alpha=0.7, label=f"{labelA} (analytical)")
        ax.plot(B["sim_pos"], B[sim_key] / 1e9, "-", lw=2.5, color=colors["B_sim"], label=f"{labelB} (simulated)")
        ax.scatter(B["ana_pos"], B[ana_key] / 1e9, s=14, facecolors="none", edgecolors=colors["B_sim"], linewidths=1.0, alpha=0.7, label=f"{labelB} (analytical)")
        ax.set_xlabel("Position from precipitate center (μm)", fontsize=12)
        ax.set_ylabel(f"$\\sigma_{{{label}}}$ (GPa)", fontsize=12)
        ax.set_title(f"Stress $\\sigma_{{{label}}}$: matrix/precipitate swap comparison", fontsize=13)
        ax.legend(frameon=False, fontsize=9, loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2)
        ax.axhline(0, color="grey", lw=0.5)
        fig.tight_layout()
        fig.savefig(fname, dpi=150)
        print(f"wrote {fname}")


if __name__ == "__main__":
    main()
