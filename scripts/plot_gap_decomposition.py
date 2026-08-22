#!/usr/bin/env python3
"""
Overlay three variants of a matrix/precipitate case against the isotropic
Eshelby analytical curve, to decompose the sim-vs-analytical gap into an
anisotropy contribution and a periodic-array/volume-fraction contribution:

  1. the original run (real, cubic-anisotropic elastic constants)
  2. an isotropic-equivalent run (same K, G, but C44 set to (C11-C12)/2,
     i.e. Zener ratio forced to 1) at the same volume fraction
  3. the same isotropic-equivalent constants at a larger domain (lower
     volume fraction, same precipitate radius)

If curve 2 tracks the analytical curve much better than curve 1, the gap
is dominated by anisotropy. If curve 3 tracks it better than curve 2, part
of the remaining gap is a periodic-array/volume-fraction effect.

Usage:
    python3 plot_gap_decomposition.py <title> \
        <original_Sigma.txt> <iso_smallvf_Sigma.txt> <iso_largevf_Sigma.txt> \
        <ana_stress.txt> <dx_in_meters> <out_prefix>
"""
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def load_sim(path, dx):
    d = np.loadtxt(path)
    j, s11, s22 = d[:, 0], d[:, 1], d[:, 2]
    center = len(j) // 2
    pos = (j - center) * dx * 1e6
    order = np.argsort(pos)
    return pos[order], s11[order], s22[order]


def load_ana(path, dx):
    ana = np.loadtxt(path)
    pos = np.concatenate([ana[:, 0], ana[:, 1]]) * dx * 1e6
    a11 = np.concatenate([ana[:, 2], ana[:, 2]])
    a22 = np.concatenate([ana[:, 3], ana[:, 3]])
    return pos, a11, a22


def main():
    if len(sys.argv) != 8:
        print(__doc__)
        sys.exit(1)

    title, orig_path, iso_small_path, iso_large_path, ana_path, dx_str, out_prefix = sys.argv[1:8]
    dx = float(dx_str)

    pos_o, s11_o, s22_o = load_sim(orig_path, dx)
    pos_s, s11_s, s22_s = load_sim(iso_small_path, dx)
    pos_c, s11_c, s22_c = load_sim(iso_large_path, dx)
    pos_i, a11, a22 = load_ana(ana_path, dx)

    for label, so, ss, sc, ai, fname in (
        ("11", s11_o, s11_s, s11_c, a11, f"{out_prefix}S11.png"),
        ("22", s22_o, s22_s, s22_c, a22, f"{out_prefix}S22.png"),
    ):
        fig, ax = plt.subplots(figsize=(8, 6))
        ax.plot(pos_o, so / 1e9, "-", lw=2.5, color="#c0392b", label="Original: real material (anisotropic)")
        ax.plot(pos_s, ss / 1e9, "-", lw=2, color="#e67e22", label="Isotropic-equivalent, same volume fraction")
        ax.plot(pos_c, sc / 1e9, "-", lw=2, color="#27ae60", label="Isotropic-equivalent, lower volume fraction")
        ax.scatter(pos_i, ai / 1e9, s=14, facecolors="none", edgecolors="#2c3e50", linewidths=1.0, label="Analytical (isotropic Eshelby)")
        ax.set_xlabel("Position from precipitate center (μm)", fontsize=12)
        ax.set_ylabel(f"$\\sigma_{{{label}}}$ (GPa)", fontsize=12)
        ax.set_title(f"{title}: gap decomposition ($\\sigma_{{{label}}}$)", fontsize=12)
        ax.legend(frameon=False, fontsize=9, loc="lower center" if label == "22" else "upper right")
        ax.axhline(0, color="grey", lw=0.5)
        fig.tight_layout()
        fig.savefig(fname, dpi=150)
        print(f"wrote {fname}")


if __name__ == "__main__":
    main()
