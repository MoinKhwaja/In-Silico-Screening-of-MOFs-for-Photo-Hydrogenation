#!/usr/bin/env python3
"""
idpp_band.py — build a CI-NEB starting band by IDPP interpolation.

Image-Dependent Pair Potential (IDPP, Smidstrup et al. JCP 2014) interpolation
avoids the atomic overlaps that plain linear interpolation produces on
bond-breaking / desorption steps.  Periodic minimum-image is used (mic=True)
so the short cell axis (e.g. 52ef7e9 a = 3.99 A) is handled correctly.

Reports the closest pairwise contact (MIC) in every generated image so a bad
path is caught before it wastes node-hours.

Usage:
  python idpp_band.py A.xyz B.xyz cell.cif out_dir [n_intermediate=5]
"""
import sys
from pathlib import Path
from ase.io import read, write
from ase.mep import NEB

MIN_CONTACT = 0.7  # Angstrom


def main():
    if len(sys.argv) < 5:
        sys.exit(__doc__)
    a_path, b_path, cif_path, out_dir = sys.argv[1:5]
    n_int = int(sys.argv[5]) if len(sys.argv) > 5 else 5
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)

    A = read(a_path)
    B = read(b_path)
    cell = read(cif_path).cell
    for at in (A, B):
        at.set_cell(cell)
        at.set_pbc(True)

    if list(A.symbols) != list(B.symbols):
        sys.exit("element-per-index mismatch between A and B")

    images = [A] + [A.copy() for _ in range(n_int)] + [B]
    neb = NEB(images)
    neb.interpolate(method="idpp", mic=True)

    tag = Path(a_path).parent.name
    worst_overall = None
    for k in range(1, n_int + 1):
        img = images[k]
        d = img.get_all_distances(mic=True)
        n = len(img)
        mind, pair = None, None
        for i in range(n):
            for j in range(i + 1, n):
                if mind is None or d[i][j] < mind:
                    mind = d[i][j]
                    pair = (img.symbols[i], i, img.symbols[j], j)
        fn = out / f"image_{k:02d}.xyz"
        write(fn, img, format="xyz",
              comment=f"{tag} IDPP image {k}/{n_int}")
        flag = "  <-- CLOSE" if mind < MIN_CONTACT else ""
        print(f"[idpp] {fn.name}: min contact {mind:.2f} A "
              f"({pair[0]}{pair[1]}-{pair[2]}{pair[3]}){flag}")
        if worst_overall is None or mind < worst_overall:
            worst_overall = mind
    verdict = "OK" if worst_overall >= MIN_CONTACT else "STILL HAS OVERLAPS"
    print(f"[idpp] {tag}: worst contact across band = {worst_overall:.2f} A  -> {verdict}")


if __name__ == "__main__":
    main()
