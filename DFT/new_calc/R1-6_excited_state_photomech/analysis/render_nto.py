#!/usr/bin/env python3
"""
Render NTO "balloon" images: the hole (where the excited electron leaves) and
particle (where it goes) isosurfaces of an excitation, drawn over the MOF
skeleton. Headless (Agg) -- no VMD/PyMOL needed.

    python3 render_nto.py <hole.cube> <particle.cube> [out.png]

Hole surface = blue, particle surface = red, each shown at +/- iso (both phases).
Atoms colored by element, bonds by covalent-radius proximity.
"""
import sys
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from skimage.measure import marching_cubes

BOHR = 0.529177210903
ZSYM = {1: "H", 5: "B", 6: "C", 7: "N", 8: "O", 9: "F", 12: "Mg", 13: "Al",
        16: "S", 17: "Cl", 30: "Zn", 28: "Ni"}
CPK = {"H": "#dddddd", "C": "#444444", "N": "#3050f8", "O": "#ff2010",
       "F": "#90e050", "Cl": "#1ff01f", "Mg": "#8aff00", "Al": "#bfa6a6",
       "Zn": "#7d80b0", "Ni": "#50d050", "S": "#ffff30"}
RCOV = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "Cl": 1.02,
        "Mg": 1.41, "Al": 1.21, "Zn": 1.22, "Ni": 1.24, "S": 1.05}


def read_cube(path):
    with open(path) as f:
        f.readline(); f.readline()
        toks = f.readline().split()
        nat = int(toks[0]); origin = np.array(list(map(float, toks[1:4]))) * BOHR
        axes = []; n = []
        for _ in range(3):
            t = f.readline().split()
            n.append(int(t[0])); axes.append(np.array(list(map(float, t[1:4]))) * BOHR)
        Z = []; xyz = []
        for _ in range(abs(nat)):
            t = f.readline().split()
            Z.append(int(float(t[0]))); xyz.append(list(map(float, t[2:5])))
        vals = np.fromstring(f.read(), sep=" ").reshape(n)
    xyz = np.array(xyz) * BOHR
    return dict(n=n, origin=origin, axes=np.array(axes), Z=Z, xyz=xyz, vals=vals)


def add_iso(ax, cube, level, color, alpha):
    v = cube["vals"]
    mx = np.abs(v).max()
    if level * mx <= 0 or np.abs(v).max() < 1e-9:
        return
    for sgn, a in ((+1, alpha), (-1, alpha * 0.55)):   # both phases, - fainter
        iso = sgn * level * mx
        if not (v.min() < iso < v.max()):
            continue
        verts, faces, _, _ = marching_cubes(v, level=iso)
        # voxel index -> cartesian via origin + i*ax0 + j*ax1 + k*ax2
        cart = cube["origin"] + verts @ cube["axes"]
        mesh = Poly3DCollection(cart[faces], alpha=a, linewidths=0)
        mesh.set_facecolor(color)
        ax.add_collection3d(mesh)


def draw_structure(ax, Z, xyz):
    syms = [ZSYM.get(z, "X") for z in Z]
    for s, (x, y, z) in zip(syms, xyz):
        ax.scatter(x, y, z, s=22 if s == "H" else 55,
                   color=CPK.get(s, "#ff66cc"), edgecolors="k", linewidths=0.3, depthshade=True)
    for i in range(len(xyz)):
        for j in range(i + 1, len(xyz)):
            d = np.linalg.norm(xyz[i] - xyz[j])
            cut = (RCOV.get(syms[i], 0.8) + RCOV.get(syms[j], 0.8)) * 1.3
            if d < cut:
                ax.plot(*zip(xyz[i], xyz[j]), color="#777777", lw=1.0)


def main():
    if len(sys.argv) < 3:
        sys.exit("usage: render_nto.py <hole.cube> <particle.cube> [out.png]")
    hole, part = read_cube(sys.argv[1]), read_cube(sys.argv[2])
    out = sys.argv[3] if len(sys.argv) > 3 else "nto.png"

    fig = plt.figure(figsize=(13, 6.5))
    for col, (title, view) in enumerate([("hole (e$^-$ origin)", (20, -60)),
                                         ("particle (e$^-$ destination)", (20, -60))]):
        ax = fig.add_subplot(1, 2, col + 1, projection="3d")
        draw_structure(ax, hole["Z"], hole["xyz"])
        if col == 0:
            add_iso(ax, hole, 0.04, "#1f6fe0", 0.45)
        else:
            add_iso(ax, part, 0.04, "#e02020", 0.45)
        ax.view_init(*view)
        ax.set_title(title, fontsize=11)
        ax.set_box_aspect([1, 1, 1]); ax.set_axis_off()
    fig.suptitle(os.path.basename(out).replace(".png", ""), fontsize=12)
    fig.tight_layout()
    fig.savefig(out, dpi=180)
    print("wrote", out)


if __name__ == "__main__":
    main()
