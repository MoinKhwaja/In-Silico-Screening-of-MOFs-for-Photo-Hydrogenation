#!/usr/bin/env python3
"""
interpolate_band.py — build a linearly-interpolated CI-NEB starting band
between two index-matched endpoint .xyz files.

Interpolation is minimum-image-aware: for every atom the displacement
B - A is wrapped into the nearest periodic image using the cell read from
a CIF.  This matters here because some frameworks have a very short axis
(e.g. 52ef7e9 has a = 3.99 A); naive Cartesian interpolation would route a
wrapped atom the long way across the cell.

Doubles as the plan's pre-flight check (Section 4 steps 1-2 + step 4):
  - asserts equal atom count and identical element per index
  - reports translation-removed RMSD and the largest single-atom displacement
  - flags any atom whose displacement needed a minimum-image correction
  - flags any < MIN_CONTACT close contact in the generated images

Usage:
  python interpolate_band.py A.xyz B.xyz cell.cif out_dir [n_images]
  (n_images = number of INTERMEDIATE images, default 5 -> image_01..image_05)
"""
import sys
import math
from pathlib import Path

MIN_CONTACT = 0.7  # Angstrom; flag generated images with closer pairs


def read_xyz(path):
    lines = Path(path).read_text().splitlines()
    n = int(lines[0].split()[0])
    comment = lines[1] if len(lines) > 1 else ""
    elems, coords = [], []
    for ln in lines[2:2 + n]:
        p = ln.split()
        elems.append(p[0])
        coords.append((float(p[1]), float(p[2]), float(p[3])))
    if len(elems) != n:
        sys.exit(f"{path}: header says {n} atoms but found {len(elems)}")
    return elems, coords, comment


def write_xyz(path, elems, coords, comment):
    out = [str(len(elems)), comment]
    for e, (x, y, z) in zip(elems, coords):
        out.append(f"{e:<4s} {x:18.10f} {y:18.10f} {z:18.10f}")
    Path(path).write_text("\n".join(out) + "\n")


def cell_vectors_from_cif(path):
    """Return the 3x3 cell matrix (rows = a,b,c) in Angstrom from CIF params."""
    g = {}
    for ln in Path(path).read_text().splitlines():
        p = ln.split()
        if len(p) >= 2 and p[0] in (
            "_cell_length_a", "_cell_length_b", "_cell_length_c",
            "_cell_angle_alpha", "_cell_angle_beta", "_cell_angle_gamma",
        ):
            g[p[0]] = float(p[1])
    a, b, c = g["_cell_length_a"], g["_cell_length_b"], g["_cell_length_c"]
    al = math.radians(g["_cell_angle_alpha"])
    be = math.radians(g["_cell_angle_beta"])
    ga = math.radians(g["_cell_angle_gamma"])
    # Standard CIF -> Cartesian (a along x, b in xy plane)
    ax = (a, 0.0, 0.0)
    bx = (b * math.cos(ga), b * math.sin(ga), 0.0)
    cx_x = c * math.cos(be)
    cx_y = c * (math.cos(al) - math.cos(be) * math.cos(ga)) / math.sin(ga)
    cx_z = math.sqrt(max(c * c - cx_x ** 2 - cx_y ** 2, 0.0))
    cx = (cx_x, cx_y, cx_z)
    return [list(ax), list(bx), list(cx)]


def mat_inv3(m):
    (a, b, c), (d, e, f), (g, h, i) = m
    det = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
    inv = [
        [(e * i - f * h), (c * h - b * i), (b * f - c * e)],
        [(f * g - d * i), (a * i - c * g), (c * d - a * f)],
        [(d * h - e * g), (b * g - a * h), (a * e - b * d)],
    ]
    return [[inv[r][k] / det for k in range(3)] for r in range(3)]


def mic_displacement(dx, cell, cell_inv):
    """Wrap a Cartesian displacement into the nearest periodic image."""
    # fractional coords of the displacement: f = dx . cell_inv (cell rows=vectors)
    f = [sum(dx[k] * cell_inv[k][j] for k in range(3)) for j in range(3)]
    shifted = False
    for j in range(3):
        r = round(f[j])
        if r != 0:
            f[j] -= r
            shifted = True
    wrapped = [sum(f[j] * cell[j][k] for j in range(3)) for k in range(3)]
    return wrapped, shifted


def main():
    if len(sys.argv) < 5:
        sys.exit(__doc__)
    a_path, b_path, cif_path, out_dir = sys.argv[1:5]
    n_img = int(sys.argv[5]) if len(sys.argv) > 5 else 5
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)

    ea, ca, _ = read_xyz(a_path)
    eb, cb, _ = read_xyz(b_path)
    if len(ea) != len(eb):
        sys.exit(f"atom count mismatch: A={len(ea)} B={len(eb)}")
    bad = [i for i, (x, y) in enumerate(zip(ea, eb)) if x != y]
    if bad:
        sys.exit(f"element-per-index mismatch at indices {bad[:10]} ...")

    cell = cell_vectors_from_cif(cif_path)
    cell_inv = mat_inv3(cell)

    # minimum-image displacement per atom
    disp, n_wrapped, max_d, sum_sq = [], 0, 0.0, 0.0
    for i in range(len(ea)):
        raw = [cb[i][k] - ca[i][k] for k in range(3)]
        wrapped, shifted = mic_displacement(raw, cell, cell_inv)
        disp.append(wrapped)
        if shifted:
            n_wrapped += 1
        d = math.sqrt(sum(v * v for v in wrapped))
        max_d = max(max_d, d)
        sum_sq += d * d
    rmsd = math.sqrt(sum_sq / len(ea))

    print(f"[interp] {Path(a_path).parent.name}: {len(ea)} atoms")
    print(f"[interp] RMS A->B displacement = {rmsd:.3f} A, max single atom = {max_d:.3f} A")
    if n_wrapped:
        print(f"[interp] minimum-image correction applied to {n_wrapped} atom(s) "
              f"(would have been mis-interpolated by naive Cartesian)")
    if rmsd < 0.05:
        print("[interp] WARNING: tiny RMSD — endpoints may have collapsed to the same structure")
    if max_d > 4.0:
        print(f"[interp] WARNING: max displacement {max_d:.2f} A > 4 A — inspect for drift / bad atom order")

    # generate intermediate images at fractions k/(n_img+1)
    written = []
    for k in range(1, n_img + 1):
        t = k / (n_img + 1)
        coords = [tuple(ca[i][j] + t * disp[i][j] for j in range(3)) for i in range(len(ea))]
        fn = out / f"image_{k:02d}.xyz"
        write_xyz(fn, ea, coords, f"interpolated image {k}/{n_img} t={t:.3f}")
        written.append(fn)
        # close-contact check
        worst = None
        for i in range(len(coords)):
            for j in range(i + 1, len(coords)):
                dx = [coords[i][m] - coords[j][m] for m in range(3)]
                w, _ = mic_displacement(dx, cell, cell_inv)
                dd = math.sqrt(sum(v * v for v in w))
                if worst is None or dd < worst[0]:
                    worst = (dd, ea[i], i, ea[j], j)
        if worst and worst[0] < MIN_CONTACT:
            print(f"[interp] WARNING {fn.name}: close contact {worst[0]:.2f} A "
                  f"between {worst[1]}{worst[2]} and {worst[3]}{worst[4]}")
    print(f"[interp] wrote {len(written)} images to {out}/")


if __name__ == "__main__":
    main()
