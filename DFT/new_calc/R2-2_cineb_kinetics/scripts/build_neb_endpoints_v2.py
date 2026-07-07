#!/usr/bin/env python3
"""Build paired NEB endpoints — v2, correspondence-preserving, site-local gas.

Fixes two defects in build_neb_endpoints.py that produced unphysical bands:

  1. SCRAMBLED CORRESPONDENCE. v1 spatially re-sorted the adsorbate atoms
     (sort_active) independently in A and B, so atom i in endpoint_A was not
     necessarily the same physical atom as atom i in endpoint_B. NEB requires a
     fixed atom identity across images.

  2. LONG-RANGE MIGRATION. v1 placed the gas molecule at the largest pore void
     (max clearance), 6-20 A from where it actually bonds, so every band was a
     long migration + reaction rather than an elementary step.

v2 exploits the fact that the converged geometries are ALREADY consistently
ordered: s_n is an exact atom-ordered prefix of s_{n+1} for s0->s1, s1->s2,
s2->s3 (verified). Therefore:

    endpoint_B = s_{n+1} native            (atoms 0..N-1 framework/adsorbate,
                                            atoms N..  = the newly bonded atoms)
    endpoint_A = s_n native (atoms 0..N-1) + the same molecule rebuilt as a
                 free gas species placed ~1 A off its PRODUCT site (atoms N..)

Index i is then the same physical atom in both endpoints by construction, and
the reactive atoms travel only ~1-2 A (pure bond formation).

s3_to_s4 (H2O leaves, net -1 atom) and s4_to_s5 (CH4 desorbs, reorder) do NOT
have prefix correspondence and are NOT elementary adsorption/bond-formation
steps; this script refuses them. Desorption (s4->s5) should be a binding-energy
calculation, not a band.

Usage:
    python build_neb_endpoints_v2.py <material_id> <transition>
"""
import math
import sys
from pathlib import Path

REPO = Path("/gs/fs/tga-harada/Moin/HTP_MOF/mof_dft")
MATERIAL_PATH = {
    "52ef7e9": REPO / "DFT/complete_dft_input/52ef7e9",
    "74ace65": REPO / "DFT/complete_dft_input/74ace65",
    "91692c9": REPO / "DFT/complete_dft_input/91692c9",
    "07c07d3": REPO / "DFT/complete_dft_input/07c07d3",
    "0e64acd": REPO / "DFT/complete_dft_input/0e64acd",
}
OUTPUT_BASE = REPO / "Review_one/new_calc/R2-2_cineb_kinetics/inputs"

PREFIX_CLEAN = {"s0_to_s1", "s1_to_s2", "s2_to_s3"}  # s_n is exact prefix of s_{n+1}
H2_HH_BOND = 0.74
CO2_CO_BOND = 1.16
# Required min gas->framework clearance in the reactant. CO2 is linear with O
# atoms protruding 1.16 A from the centre, so it needs more room than a compact
# H2 or the reactant ends up strained (an 8 eV-too-high endpoint was seen with
# 1.4 A on s0->s1). Keyed by the sorted element set of the added molecule.
MIN_CLEARANCE = {("H", "H"): 1.4, ("C", "O", "O"): 2.2}
LIFTS = [1.0, 1.25, 1.5, 1.75, 2.0, 2.25, 2.5, 2.75, 3.0, 3.25, 3.5]  # smallest-first


def last_frame(path):
    L = Path(path).read_text().splitlines()
    n = int(L[0].split()[0]); fl = n + 2
    s = (len(L) // fl - 1) * fl
    atoms = []
    for ln in L[s + 2:s + 2 + n]:
        p = ln.split()
        atoms.append((p[0], float(p[1]), float(p[2]), float(p[3])))
    return atoms


def write_xyz(path, atoms, comment):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as f:
        f.write(f"{len(atoms)}\n{comment}\n")
        for el, x, y, z in atoms:
            f.write(f"  {el:2s}  {x:18.10f}  {y:18.10f}  {z:18.10f}\n")


def pos(a): return (a[1], a[2], a[3])
def sub(a, b): return tuple(x - y for x, y in zip(a, b))
def add(a, b): return tuple(x + y for x, y in zip(a, b))
def scal(a, s): return tuple(x * s for x in a)
def dist(a, b): return math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))
def norm(a):
    n = math.sqrt(sum(x * x for x in a))
    return tuple(x / n for x in a) if n > 1e-9 else (0.0, 0.0, 1.0)


# ---- minimum-image (PBC) distance: the cell has a 3.99 A axis, so a periodic
# ---- image is often the true nearest neighbour. All clearance / direction /
# ---- migration math MUST use this, not plain Cartesian distance.
_CELL = {"vecs": None}  # set in main()


def read_cell(cif_path):
    a = b = c = al = be = ga = None
    for line in Path(cif_path).read_text().splitlines():
        p = line.split()
        if len(p) < 2:
            continue
        k, v = p[0], p[1]
        if k == "_cell_length_a": a = float(v)
        elif k == "_cell_length_b": b = float(v)
        elif k == "_cell_length_c": c = float(v)
        elif k == "_cell_angle_alpha": al = math.radians(float(v))
        elif k == "_cell_angle_beta": be = math.radians(float(v))
        elif k == "_cell_angle_gamma": ga = math.radians(float(v))
    av = (a, 0.0, 0.0)
    bv = (b * math.cos(ga), b * math.sin(ga), 0.0)
    cx = c * math.cos(be)
    cy = c * (math.cos(al) - math.cos(be) * math.cos(ga)) / math.sin(ga)
    cz = math.sqrt(max(c * c - cx * cx - cy * cy, 0.0))
    return (av, bv, (cx, cy, cz))


def mic_dist(p, q):
    """Minimum-image distance using the 27 nearest periodic images."""
    av, bv, cv = _CELL["vecs"]
    d0 = sub(p, q)
    best = float("inf")
    for ia in (-1, 0, 1):
        for ib in (-1, 0, 1):
            for ic in (-1, 0, 1):
                s = (ia*av[0]+ib*bv[0]+ic*cv[0],
                     ia*av[1]+ib*bv[1]+ic*cv[1],
                     ia*av[2]+ib*bv[2]+ic*cv[2])
                dd = math.sqrt((d0[0]-s[0])**2 + (d0[1]-s[1])**2 + (d0[2]-s[2])**2)
                if dd < best:
                    best = dd
    return best


def outward_dir(site, ref_atoms):
    """Unit vector from the (minimum-image) nearest heavy atom toward `site`."""
    heavy = [a for a in ref_atoms if a[0] != "H"]
    nearest = min(heavy, key=lambda a: mic_dist(pos(a), site))
    return norm(sub(site, pos(nearest)))


def fib_hemisphere(base, n=120):
    """n approx-even unit vectors on the hemisphere around `base` (dot>0)."""
    out = []
    phi = math.pi * (3.0 - math.sqrt(5.0))
    for i in range(n):
        y = 1.0 - (i / float(n - 1)) * 2.0
        r = math.sqrt(max(1.0 - y * y, 0.0))
        v = (math.cos(phi * i) * r, y, math.sin(phi * i) * r)
        if sum(p * q for p, q in zip(v, base)) > 0.2:  # keep outward hemisphere
            out.append(norm(v))
    return out


def construct(els, added_product, center):
    """Build the gas molecule (element order = els) centered at `center`,
    oriented from the product geometry. Returns list of (el,x,y,z)."""
    if els == ["H", "H"]:
        axis = norm(sub(pos(added_product[0]), pos(added_product[1])))
        return [("H",) + add(center, scal(axis, H2_HH_BOND / 2)),
                ("H",) + sub(center, scal(axis, H2_HH_BOND / 2))]
    if sorted(els) == ["C", "O", "O"]:
        ci = els.index("C")
        o_idx = [i for i in range(3) if i != ci]
        axis = norm(sub(pos(added_product[o_idx[0]]), pos(added_product[o_idx[1]])))
        built = [None, None, None]
        built[ci] = ("C",) + center
        built[o_idx[0]] = ("O",) + add(center, scal(axis, CO2_CO_BOND))
        built[o_idx[1]] = ("O",) + sub(center, scal(axis, CO2_CO_BOND))
        return built
    raise RuntimeError(f"Unsupported added-atom set: {els}")


def build_reactant_gas(added_product, sn_atoms):
    """Place the molecule at its PRODUCT site, lifted off the surface, choosing
    the (direction, lift) that achieves clearance >= MIN_CLEARANCE with the
    SMALLEST migration. Searches lifts smallest-first; at each lift tries the
    surface normal first, then a hemisphere of directions; returns as soon as a
    clearance-satisfying placement is found (so migration stays minimal)."""
    els = [a[0] for a in added_product]
    centroid = scal((0, 0, 0), 0)
    for a in added_product:
        centroid = add(centroid, pos(a))
    centroid = scal(centroid, 1.0 / len(added_product))
    base = outward_dir(centroid, sn_atoms)
    dirs = [base] + fib_hemisphere(base, 120)
    need = MIN_CLEARANCE[tuple(sorted(els))]

    def clearance(gas):
        return min(mic_dist(pos(g), pos(a)) for g in gas for a in sn_atoms)

    def migration(gas):
        return sum(mic_dist(pos(g), pos(p)) for g, p in zip(gas, added_product))

    best = None
    for lift in LIFTS:
        cands = []
        for d in dirs:
            gas = construct(els, added_product, add(centroid, scal(d, lift)))
            if clearance(gas) >= need:
                cands.append((migration(gas), gas))
        if cands:
            best = min(cands, key=lambda t: t[0])[1]
            break
    if best is None:  # fallback: max-clearance at the largest lift
        gas = max((construct(els, added_product, add(centroid, scal(d, LIFTS[-1])))
                   for d in dirs), key=clearance)
        best = gas
    return best


def min_contact(gas, all_atoms):
    return min(mic_dist(pos(g), pos(a)) for g in gas for a in all_atoms)


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    material, transition = sys.argv[1], sys.argv[2]
    if material not in MATERIAL_PATH:
        sys.exit(f"Unknown material: {material}")
    if transition not in PREFIX_CLEAN:
        sys.exit(f"v2 only handles prefix-clean steps {sorted(PREFIX_CLEAN)}; "
                 f"'{transition}' (atom removal / reorder) needs separate handling "
                 f"(desorption -> binding energy).")

    n_from = int(transition[1])
    n_to = int(transition.split("_to_s")[1])
    path = MATERIAL_PATH[material]
    _CELL["vecs"] = read_cell(path / f"s{n_to}.cif")  # PBC for all distance math
    sn = last_frame(path / f"s{n_from}-pos-1.xyz")
    sm = last_frame(path / f"s{n_to}-pos-1.xyz")

    # verify prefix correspondence
    if [a[0] for a in sm[:len(sn)]] != [a[0] for a in sn]:
        sys.exit(f"s{n_from} is NOT an element-prefix of s{n_to}; cannot use v2.")
    added_product = sm[len(sn):]
    if not added_product:
        sys.exit("No added atoms; nothing to build.")

    gas = build_reactant_gas(added_product, sn)

    endpoint_A = list(sn) + gas
    endpoint_B = list(sm)

    # invariants
    assert len(endpoint_A) == len(endpoint_B), "atom count mismatch"
    assert [a[0] for a in endpoint_A] == [a[0] for a in endpoint_B], "element-order mismatch"

    out_dir = OUTPUT_BASE / material / transition
    write_xyz(out_dir / "endpoint_A.xyz", endpoint_A,
              f"{material} {transition} A (s{n_from} + site-local gas) v2")
    write_xyz(out_dir / "endpoint_B.xyz", endpoint_B,
              f"{material} {transition} B (s{n_to} native) v2")

    # report
    mig = [mic_dist(pos(gas[i]), pos(added_product[i])) for i in range(len(gas))]
    print(f"{material} {transition}  (v2, prefix-clean)")
    print(f"  atoms: {len(endpoint_A)} (A) == {len(endpoint_B)} (B), elements aligned")
    print(f"  added gas ({[g[0] for g in gas]}): reactant->product migration "
          f"{', '.join(f'{m:.2f}A' for m in mig)}")
    print(f"  min gas-to-framework contact in A: {min_contact(gas, sn):.2f} A")
    print(f"  wrote {out_dir}/endpoint_A.xyz , endpoint_B.xyz")


if __name__ == "__main__":
    main()
