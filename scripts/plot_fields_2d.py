#!/usr/bin/env python3
"""
Stress maps on the mid-plane (z = nz/2) through the precipitate centre, for both
Ni/Al cases: sigma_xx, sigma_yy and von Mises stress.

Usage:
    python3 plot_fields_2d.py <case1_dir> <case2_dir> <out.png>

Each case directory must contain stress_field.bin and input_params.txt.
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import Circle
from matplotlib.colors import LinearSegmentedColormap

VM_CMAP = LinearSegmentedColormap.from_list("vm", plt.get_cmap("RdBu_r")(np.linspace(0.5, 1.0, 256)))

LABELS = ["Ni matrix, Al precipitate", "Al matrix, Ni precipitate"]

plt.rcParams.update({"font.size": 15, "axes.linewidth": 1.1})


def read_params(path):
    p = {}
    for line in open(path):
        t = line.split()
        if len(t) >= 2:
            p[t[0]] = t[1]
    return p


def load(case_dir):
    p = read_params(os.path.join(case_dir, "input_params.txt"))
    nx, ny, nz = int(p["nx"]), int(p["ny"]), int(p["nz"])
    dx = float(p["dx"]) * 1e6
    r = float(p["ppt_size"]) * 1e6
    s = np.fromfile(os.path.join(case_dir, "stress_field.bin"), dtype=np.float32)
    s = s.reshape(6, nx, ny, nz) / 1e9
    return s, dx, r


def invariants(s):
    h = (s[0] + s[1] + s[2]) / 3.0
    vm = np.sqrt(0.5 * ((s[0] - s[1]) ** 2 + (s[1] - s[2]) ** 2 + (s[2] - s[0]) ** 2)
                 + 3.0 * (s[3] ** 2 + s[4] ** 2 + s[5] ** 2))
    return h, vm


def main():
    if len(sys.argv) != 4:
        print(__doc__)
        sys.exit(1)
    cases = sys.argv[1:3]
    out = sys.argv[3]

    planes = []
    for c in cases:
        s, dx, r = load(c)
        k = s.shape[3] // 2
        _, vm = invariants(s[:, :, :, k])
        planes.append((s[0, :, :, k], s[1, :, :, k], vm, dx, r))

    titles = [r"$\sigma_{xx}$", r"$\sigma_{yy}$", r"von Mises $\sigma_{vM}$"]
    lim_xx = max(max(np.abs(p[0]).max(), np.abs(p[1]).max()) for p in planes)
    lim_h = lim_xx

    fig, axes = plt.subplots(2, 3, figsize=(14, 9.6), constrained_layout=True)
    ims = [None] * 3
    for row, (sxx, syy, vm, dx, r) in enumerate(planes):
        n = sxx.shape[0]
        half = n * dx / 2
        ext = [-half, half, -half, half]
        fields = [sxx, syy, vm]
        norms = [TwoSlopeNorm(0, -lim_xx, lim_xx), TwoSlopeNorm(0, -lim_h, lim_h), None]
        cmaps = ["RdBu_r", "RdBu_r", VM_CMAP]
        xc = (np.arange(n) - n // 2) * dx
        core = np.hypot(xc[:, None], xc[None, :]) < 0.7 * r
        ppt_color = plt.get_cmap("RdBu_r")(norms[0](sxx[core].mean()))
        for col in range(3):
            ax = axes[row, col]
            kw = dict(origin="lower", extent=ext, cmap=cmaps[col], interpolation="bilinear")
            if norms[col] is not None:
                kw["norm"] = norms[col]
            else:
                kw["vmin"], kw["vmax"] = 0, lim_xx
            ims[col] = ax.imshow(fields[col].T, **kw)
            if col < 2:
                ax.add_patch(Circle((0, 0), r, fill=False, ls="--", lw=1.4,
                                    color="k"))
            else:
                ax.add_patch(Circle((0.5 * dx, 0.5 * dx), r + 0.5 * dx, color=ppt_color))
            if row == 0 and col == 0:
                ax.plot([0, 0], [-half, half], color="#1b9e3e", lw=2.2)
                ax.text(3, half - 4, "1D line", color="#1b9e3e", fontsize=14,
                        fontweight="bold", va="top")
            ax.set_xticks([-50, 0, 50])
            ax.set_yticks([-50, 0, 50])
            if row == 0:
                ax.set_title(titles[col], pad=10)
            if row == 1:
                ax.set_xlabel("x (µm)")
            if col == 0:
                ax.set_ylabel(f"{LABELS[row]}\n\ny (µm)")
    for col in range(3):
        cb = fig.colorbar(ims[col], ax=axes[:, col], orientation="horizontal",
                          shrink=0.85, pad=0.02, aspect=25,
                          extend="max" if col == 2 else "neither")
        cb.set_label("stress (GPa)")
    fig.savefig(out, dpi=200)
    print("wrote", out)


if __name__ == "__main__":
    main()
