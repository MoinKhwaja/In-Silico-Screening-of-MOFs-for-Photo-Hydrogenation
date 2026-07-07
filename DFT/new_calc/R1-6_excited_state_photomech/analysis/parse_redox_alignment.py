#!/usr/bin/env python3
"""
R1-6 Phase 1 / Option A post-processing  (band-edge alignment vs CO2RR/HER/OER)
===============================================================================
Run AFTER the HSE06+ADMM single-points finish.

    python3 parse_redox_alignment.py            # all staged candidates
    python3 parse_redox_alignment.py 52ef7e9    # a subset

Output: analysis/redox_alignment.csv

METHOD (important — this is NOT the plan's original sec 6.1 recipe).
The plan proposed referencing the band edges to vacuum via the *planar-averaged*
Hartree potential along the longest axis. That FAILS for dense 3-D MOFs: a planar
average smears framework atoms across every height, so it never isolates a vacuum
plateau (observed flatness ±0.26–1.05 eV; unphysical SHE edges of -4 to -8 V).

Periodic Delta-SCF (IP/EA from charged cells) was also tried and rejected: a
charged periodic cell is referenced to the crystal's internal AVERAGE potential
(G=0≡0), not to vacuum, so it carries the same bulk-reference limitation.

What works here is the IN-PORE vacuum level: sample the Hartree potential at the
3-D pore VOID (the lowest-electron-density voxels). For a porous framework this
plateau IS a real local vacuum, referenced to the same zero as the KS eigenvalues
— and it is the physically correct reference for a guest CO2 molecule sitting in
the pore. Plateau spread (std over the void voxels) is reported per candidate as
the reliability metric: large-pore MOFs give ±<0.03 eV; the tightest pores ±0.18.

    V_pore        = mean Hartree over the lowest 0.5% density voxels
    E_x_vs_SHE    = -(E_x - V_pore) - 4.44      (x = HOMO/LUMO; 4.44 V = SHE vs vacuum)
"""

import csv
import os
import re
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = os.path.join(HERE, "..", "runs")
H = 27.211386245988
SHE_VS_VACUUM = 4.44
VOID_FRACTION = 0.005          # lowest 0.5% density voxels define the pore void

# Reference potentials vs SHE at pH 7. H+/H2 (= the HER couple, -0.41 V) is the
# HOLE acceptor here: this is H2-DRIVEN photo-hydrogenation, so the supplied H2
# quenches the hole (H2 + 2h+ -> 2H+), NOT water oxidation. Water oxidation
# (H2O/O2, +0.82 V) is therefore NOT a capability requirement and is omitted from
# the criterion; it is retained only as a context value.
REDOX = {
    "CO2/CO2-": -1.85, "HCOOH/CO2": -0.61, "CO/CO2": -0.53, "CH2O/CO2": -0.48,
    "CH3OH/CO2": -0.38, "CH4/CO2": -0.24, "H+/H2": -0.41, "H2O/O2": +0.82,
}


def _read_cube(path):
    """Return (grid_dims, values_3d) for a Gaussian cube; values fastest in z."""
    with open(path) as f:
        f.readline(); f.readline()
        nat = int(f.readline().split()[0])
        n = [int(f.readline().split()[0]) for _ in range(3)]
        for _ in range(abs(nat)):
            f.readline()
        vals = np.fromstring(f.read(), sep=" ")
    return n, vals.reshape(n)


def _parse_homo_lumo(out_path):
    """(e_homo_eV, e_lumo_eV) vs the calc's internal zero, cross-spin for UKS.
    CP2K prints, per spin and in matching order:
        Fermi Energy [eV] : <E_HOMO,spin> ;  HOMO - LUMO gap [eV] : <gap,spin>
    HOMO = max_spin(Fermi); LUMO = min_spin(Fermi+gap)."""
    txt = open(out_path, errors="replace").read()
    fer = [float(x) for x in re.findall(r"Fermi Energy \[eV\]\s*:\s*(-?\d+\.\d+)", txt)]
    gap = [float(x) for x in re.findall(r"HOMO - LUMO gap \[eV\]\s*:\s*(-?\d+\.\d+)", txt)]
    if not fer or not gap:
        return None, None
    nsp = 2 if re.search(r"occupied subspace spin\s+2", txt) else 1
    fer, gap = fer[-nsp:], gap[-nsp:]
    if len(fer) != len(gap):
        return None, None
    return max(fer), min(f + g for f, g in zip(fer, gap))


def _inpore_vacuum(rundir):
    """(V_pore_eV, spread_eV) from the Hartree potential at the pore void
    (lowest-density voxels of the paired density + v_hartree cubes)."""
    dpath = os.path.join(rundir, "hse06_sp-ELECTRON_DENSITY-1_0.cube")
    vpath = os.path.join(rundir, "hse06_sp-v_hartree-1_0.cube")
    if not (os.path.exists(dpath) and os.path.exists(vpath)):
        return None, None
    nd, dens = _read_cube(dpath)
    nv, vh = _read_cube(vpath)
    if nd != nv:
        return None, None
    fd, fv = dens.ravel(), vh.ravel()
    k = max(1, int(len(fd) * VOID_FRACTION))
    sel = np.argsort(fd)[:k]
    return float(fv[sel].mean()) * H, float(fv[sel].std()) * H


def main():
    ids = sys.argv[1:] or sorted(
        d for d in os.listdir(RUNS)
        if os.path.exists(os.path.join(RUNS, d, "optA_hybrid_singlepoint", "hse06_sp.out")))
    rows = []
    for cid in ids:
        d = os.path.join(RUNS, cid, "optA_hybrid_singlepoint")
        out = os.path.join(d, "hse06_sp.out")
        if not os.path.exists(out) or "PROGRAM ENDED" not in open(out, errors="replace").read():
            print(f"  {cid}: not finished — skipping"); continue
        e_homo, e_lumo = _parse_homo_lumo(out)
        v_pore, spread = _inpore_vacuum(d)
        row = {"candidate": cid, "gap_eV": round(e_lumo - e_homo, 3) if e_homo else None,
               "V_pore_eV": round(v_pore, 3) if v_pore is not None else None,
               "pore_plateau_std_eV": round(spread, 3) if spread is not None else None}
        if e_homo is not None and v_pore is not None:
            homo_she = -(e_homo - v_pore) - SHE_VS_VACUUM
            lumo_she = -(e_lumo - v_pore) - SHE_VS_VACUUM
            row["E_HOMO_vs_SHE_V"] = round(homo_she, 2)
            row["E_LUMO_vs_SHE_V"] = round(lumo_she, 2)
            # capability flags. Electron side: LUMO must be ABOVE (more negative
            # than) the CO2 reduction rung. Hole side: HOMO must be BELOW (more
            # positive than) H+/H2 so the supplied H2 can quench the hole.
            row["reduces_CH4_CO2"] = lumo_she < REDOX["CH4/CO2"]
            row["reduces_1e_CO2"] = lumo_she < REDOX["CO2/CO2-"]
            row["oxidizes_H2"] = homo_she > REDOX["H+/H2"]
            row["photocatalyst"] = bool(row["reduces_CH4_CO2"] and row["oxidizes_H2"])
        rows.append(row)

    cols = ["candidate", "gap_eV", "V_pore_eV", "pore_plateau_std_eV",
            "E_HOMO_vs_SHE_V", "E_LUMO_vs_SHE_V",
            "reduces_CH4_CO2", "reduces_1e_CO2", "oxidizes_H2", "photocatalyst"]
    out_csv = os.path.join(HERE, "redox_alignment.csv")
    with open(out_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols); w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c) for c in cols})

    print(f"{'cand':9} {'gap':>5} {'Vpore':>7} {'spread':>7} {'HOMO_SHE':>9} {'LUMO_SHE':>9} {'photocat':>8}")
    for r in sorted(rows, key=lambda x: x.get("E_LUMO_vs_SHE_V") or 0):
        flag = "" if r.get("pore_plateau_std_eV", 0) is None or r["pore_plateau_std_eV"] < 0.05 else " (soft ref)"
        print(f"{r['candidate']:9} {r['gap_eV']:>5} {r['V_pore_eV']:>+7.3f} "
              f"{r['pore_plateau_std_eV']:>7.3f} {r.get('E_HOMO_vs_SHE_V',0):>+9.2f} "
              f"{r.get('E_LUMO_vs_SHE_V',0):>+9.2f} {str(r.get('photocatalyst')):>8}{flag}")
    print(f"\nWrote {out_csv}")
    print("Redox rungs vs SHE:", ", ".join(f"{k} {v:+.2f}" for k, v in REDOX.items()))


if __name__ == "__main__":
    main()
