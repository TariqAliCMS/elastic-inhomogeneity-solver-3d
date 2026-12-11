#!/usr/bin/env python3
"""
3D cut-away view of one stress component around the precipitate: the simulation
box with one octant removed, coloured by stress, plus the precipitate surface.

Usage:
    python3 plot_field_3d.py <case_dir> <out.png> [component] [title]

component: xx, yy, zz, h (hydrostatic) or vm (von Mises); default xx.
The case directory must contain stress_field.bin and input_params.txt.
"""
import os
import sys

import numpy as np
import pyvista as pv

COMP = {"xx": 0, "yy": 1, "zz": 2}
NAMES = {"xx": "sigma_xx (GPa)", "yy": "sigma_yy (GPa)", "zz": "sigma_zz (GPa)",
         "h": "hydrostatic stress (GPa)", "vm": "von Mises stress (GPa)"}
HALF = 48.0


def read_params(path):
    p = {}
    for line in open(path):
        t = line.split()
        if len(t) >= 2:
            p[t[0]] = t[1]
    return p


def main():
    if len(sys.argv) < 3:
        print(__doc__)
        sys.exit(1)
    case, out = sys.argv[1:3]
    comp = sys.argv[3] if len(sys.argv) > 3 else "xx"
    title = sys.argv[4] if len(sys.argv) > 4 else ""

    p = read_params(os.path.join(case, "input_params.txt"))
    nx, ny, nz = int(p["nx"]), int(p["ny"]), int(p["nz"])
    dx = float(p["dx"]) * 1e6
    r = float(p["ppt_size"]) * 1e6
    s = np.fromfile(os.path.join(case, "stress_field.bin"), dtype=np.float32)
    s = s.reshape(6, nx, ny, nz) / 1e9

    if comp in COMP:
        f = s[COMP[comp]]
    elif comp == "h":
        f = (s[0] + s[1] + s[2]) / 3
    else:
        f = np.sqrt(0.5 * ((s[0] - s[1]) ** 2 + (s[1] - s[2]) ** 2 + (s[2] - s[0]) ** 2)
                    + 3 * (s[3] ** 2 + s[4] ** 2 + s[5] ** 2))

    grid = pv.ImageData(dimensions=(nx, ny, nz), spacing=(dx, dx, dx),
                        origin=(-nx * dx / 2, -ny * dx / 2, -nz * dx / 2))
    grid.point_data["s"] = np.transpose(f, (2, 1, 0)).ravel()
    grid = grid.clip_box(bounds=(-HALF, HALF, -HALF, HALF, -HALF, HALF), invert=False)

    x = grid.points
    keep = ~((x[:, 0] > 0) & (x[:, 1] < 0) & (x[:, 2] > 0))
    cut = grid.extract_points(keep, adjacent_cells=False).extract_surface(algorithm="dataset_surface")

    if comp in ("vm",):
        cmap, clim = "magma", (0, float(f.max()))
    else:
        lim = float(np.abs(f).max())
        cmap, clim = "RdBu_r", (-lim, lim)

    pl = pv.Plotter(off_screen=True, window_size=(1200, 1250))
    pl.set_background("white")
    pl.add_mesh(cut, scalars="s", cmap=cmap, clim=clim, lighting=False,
                scalar_bar_args=dict(title=NAMES[comp], vertical=False, color="black",
                                     title_font_size=30, label_font_size=28,
                                     position_x=0.2, position_y=0.04,
                                     height=0.09, width=0.6, n_labels=5, fmt="%.1f"))
    pl.add_mesh(cut.extract_feature_edges(feature_angle=60), color="white" if comp == "vm" else "black", line_width=2)
    if title:
        pl.add_text(title, position="upper_edge", font_size=22, color="black")
    pl.camera_position = [(230, -200, 170), (0, 0, -8), (0, 0, 1)]
    pl.camera.zoom(0.93)
    pl.screenshot(out)
    print("wrote", out)


if __name__ == "__main__":
    main()
