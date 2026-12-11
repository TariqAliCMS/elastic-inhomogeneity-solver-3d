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
from PIL import Image
import matplotlib
import matplotlib.colors

COMP = {"xx": 0, "yy": 1, "zz": 2}
NAMES = {"xx": "sigma_xx (GPa)", "yy": "sigma_yy (GPa)", "zz": "sigma_zz (GPa)",
         "h": "hydrostatic stress (GPa)", "vm": "von Mises stress (GPa)"}
HALF = 48.0
PPT_COLOR = "#0b3c6f"
VM_CMAP = matplotlib.colors.LinearSegmentedColormap.from_list("vm", matplotlib.colormaps["RdBu_r"](np.linspace(0.5, 1.0, 256)))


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
        k = nz // 2
        lim = float(max(np.abs(s[0][:, :, k]).max(), np.abs(s[1][:, :, k]).max()))
        cmap, clim = "RdBu_r", (-lim, lim)
        X = (np.arange(nx) - nx // 2) * dx
        core = np.hypot(X[:, None], X[None, :]) < 0.7 * r
        sxx_in = float(s[0][:, :, k][core].mean())
        ppt_color = matplotlib.colormaps["RdBu_r"](0.5 * (1 + sxx_in / lim))[:3]
    else:
        lim = float(np.abs(f).max())
        cmap, clim = "RdBu_r", (-lim, lim)

    pl = pv.Plotter(off_screen=True, window_size=(1200, 1250))
    pl.set_background("white")
    rc = np.linalg.norm(cut.cell_centers().points, axis=1)
    inside = np.where(rc < r)[0]
    outside = np.where(rc >= r)[0]
    ppt = cut.extract_cells(inside)
    cut = cut.extract_cells(outside)
    pl.add_mesh(ppt, color=ppt_color if comp == "vm" else PPT_COLOR, lighting=False)
    pl.add_mesh(cut, scalars="s", cmap=cmap, clim=clim, lighting=False,
                scalar_bar_args=dict(title=NAMES[comp], vertical=False, color="black",
                                     title_font_size=44, label_font_size=42,
                                     position_x=0.12, position_y=0.03,
                                     height=0.11, width=0.76, n_labels=3, fmt="%.1f"))
    box = grid.extract_points(keep, adjacent_cells=False).extract_surface(algorithm="dataset_surface")
    pl.add_mesh(box.extract_feature_edges(feature_angle=60), color="black", line_width=2)
    if title:
        pl.add_text(title, position="upper_edge", font_size=22, color="black")
    pl.camera_position = [(230, -200, 170), (0, 0, -8), (0, 0, 1)]
    pl.camera.zoom(0.93)
    img = pl.screenshot(None, return_img=True)
    mask = (img[:, :, :3] < 250).any(axis=2)
    ys, xs = np.where(mask)
    pad = 10
    img = img[max(ys.min() - pad, 0):ys.max() + pad, max(xs.min() - pad, 0):xs.max() + pad]
    Image.fromarray(img).save(out)
    print("wrote", out)


if __name__ == "__main__":
    main()
