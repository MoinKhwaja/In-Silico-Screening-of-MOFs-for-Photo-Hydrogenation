"""
Build PHVA inputs for the REACTANT endpoints (band replica 1) of the six
TS-Hessian bands, so DeltaG-double-dagger = [E_CI + G_corr(TS)] - [E_A +
G_corr(A)] can be formed fully consistently (same supercell, same frozen
framework, same active-atom list as the corresponding tsfreq/ job).

The FIXED_ATOMS list is read verbatim from the sibling tsfreq/ts_freq.inp
so the active subsystem is guaranteed identical between TS and reactant.

Outputs: runs/<mat>/<band>/reactfreq/{react_freq.inp,.subsys, react_final.xyz,
cell.cif, kinds_only.inc, react_freq-RESTART.wfn, job.sh}
Submit each with:  qsub -g tga-harada job.sh
"""
from __future__ import annotations
import re
import shutil
from pathlib import Path

import build_ts_hessians as ts

RUNS = ts.RUNS

def fixed_list_from_tsinp(band: Path) -> str:
    txt = (band / "tsfreq" / "ts_freq.inp").read_text()
    m = re.search(r"^\s*LIST (.+)$", txt, re.M)
    return m.group(1).strip()

def main():
    for mat, band_name, rep, _ea in ts.TARGETS:
        band = RUNS / mat / band_name
        nrep = len(ts.band_energies(band))
        ep_a = ts.replica_file(band, "cineb-pos-Replica_nr_{tag}-1.xyz", 1, nrep, "")
        wfn = ts.replica_file(band, "cineb-BAND{tag}-RESTART.wfn", 1, nrep, "")
        atoms = ts.read_last_frame(ep_a)
        fixed = fixed_list_from_tsinp(band)
        n_fixed = len(fixed.split())
        n_active = len(atoms) - n_fixed
        print(f"{mat}/{band_name}: reactant endpoint, n_total={len(atoms)}, "
              f"active={n_active} (same list as tsfreq)")

        dst = band / "reactfreq"
        dst.mkdir(exist_ok=True)
        with (dst / "react_final.xyz").open("w") as f:
            f.write(f"{len(atoms)}\n{mat} {band_name} reactant endpoint (replica 1)\n")
            for el, x, y, z in atoms:
                f.write(f"{el:<4s} {x:18.10f} {y:18.10f} {z:18.10f}\n")
        shutil.copy(band / "cell.cif", dst / "cell.cif")
        shutil.copy(band / "kinds_only.inc", dst / "kinds_only.inc")
        shutil.copy(wfn, dst / "react_freq-RESTART.wfn")

        inp = ts.INP_TEMPLATE.format(
            mat=mat, band=band_name, rep=1, ea=0.0,
            n_active=n_active, n_move="n/a", n_fw="n/a",
            n_fixed=n_fixed, n_total=len(atoms), fixed_atoms=fixed,
        ).replace("PROJECT_NAME       ts_freq", "PROJECT_NAME       react_freq") \
         .replace("@INCLUDE 'ts_freq.subsys'", "@INCLUDE 'react_freq.subsys'") \
         .replace("Climbing image: replica 1", "REACTANT endpoint: replica 1") \
         .replace("Expect exactly ONE imaginary mode localized on the reaction coordinate.",
                  "Reactant minimum: expect NO significant imaginary modes.")
        (dst / "react_freq.inp").write_text(inp)
        (dst / "react_freq.subsys").write_text(
            ts.SUBSYS_TEMPLATE.replace("ts_final.xyz", "react_final.xyz"))
        short = band_name.replace("_to_", "").replace("_band", "").replace("_min", "m").replace("A", "a")
        (dst / "job.sh").write_text(
            ts.JOB_TEMPLATE.format(mat=mat, short="R" + short, band=band_name, rep=1)
            .replace("ts_freq", "react_freq")
            .replace("TS partial-Hessian on the", "Reactant-endpoint partial-Hessian for the")
            .replace("climbing image (replica 1)", "band (replica 1 minimum)"))

if __name__ == "__main__":
    main()
