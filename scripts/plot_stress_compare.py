#!/usr/bin/env python3
"""
Both stress components through the precipitate centre, for two
matrix/precipitate cases, simulation vs. the Eshelby solution:
  left  - tangential stress sigma11 (around the precipitate)
  right - radial stress sigma22     (pointing away from the centre)

Usage:
    python3 plot_stress_compare.py \
        <caseA_dir> <caseA_label> <caseB_dir> <caseB_label> <dx_in_meters> <out.png>

Each case dir must contain Sigma.txt and ana_stress.txt (see plot_stress.py
for column formats).
"""
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

R0_UM = 24.0
plt.rcParams.update({"font.size": 17, "axes.linewidth": 1.2,
                     "xtick.labelsize": 16, "ytick.labelsize": 16})


def load_case(case_dir, dx):
    sim = np.loadtxt(f"{case_dir}/Sigma.txt")
    x = (sim[:, 0] - len(sim) // 2) * dx * 1e6
    o = np.argsort(x)
    ana = np.loadtxt(f"{case_dir}/ana_stress.txt")
    xa = np.concatenate([ana[:, 0], ana[:, 1]]) * dx * 1e6
    oa = np.argsort(xa)
    return {"x": x[o], "11": sim[o, 1] / 1e9, "22": sim[o, 2] / 1e9,
            "xa": xa[oa],
            "a11": np.concatenate([ana[:, 2], ana[:, 2]])[oa] / 1e9,
            "a22": np.concatenate([ana[:, 3], ana[:, 3]])[oa] / 1e9}


def main():
    if len(sys.argv) != 7:
        print(__doc__)
        sys.exit(1)
    dirA, labelA, dirB, labelB, dx_str, out = sys.argv[1:7]
    dx = float(dx_str)
    cases = [(load_case(dirA, dx), labelA, "#c0392b"),
             (load_case(dirB, dx), labelB, "#1f3b57")]

    fig, axes = plt.subplots(1, 2, figsize=(12, 6.0))
    titles = {"11": "Tangential stress $\\sigma_{11}$\n(around the precipitate)",
              "22": "Radial stress $\\sigma_{22}$\n(pointing away from the centre)"}
    for ax, comp in zip(axes, ("11", "22")):
        ax.axvspan(-R0_UM, R0_UM, color="#eef2f7", zorder=0)
        for c, _, col in cases:
            ax.plot(c["xa"][::2], c["a" + comp][::2], "o", ms=5.5, mfc="white",
                    mec=col, mew=1.3, zorder=3)
            ax.plot(c["x"], c[comp], "-", lw=2.4, color=col, zorder=2)
        ax.axhline(0, color="grey", lw=0.6)
        ax.set_xlim(-64, 64)
        ax.set_title(titles[comp], fontsize=18)
        ax.set_xlabel("distance from centre (µm)")
        ax.set_ylabel("stress (GPa)")
        ymin, ymax = ax.get_ylim()
        ax.text(0, ymax - 0.04 * (ymax - ymin), "precipitate", ha="center",
                va="top", fontsize=14, color="#5b6b7f")
    handles = [Line2D([], [], color=col, lw=3, label=lab) for _, lab, col in cases] + [
        Line2D([], [], color="k", lw=2.4, label="simulation"),
        Line2D([], [], color="k", marker="o", ls="", mfc="white", ms=6,
               label="Eshelby (analytical)")]
    fig.legend(handles=handles, frameon=False, ncol=4, loc="lower center",
               fontsize=14, bbox_to_anchor=(0.5, -0.01),
               handlelength=1.6, columnspacing=1.2)
    fig.tight_layout(rect=(0, 0.09, 1, 1))
    fig.savefig(out, dpi=300)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
