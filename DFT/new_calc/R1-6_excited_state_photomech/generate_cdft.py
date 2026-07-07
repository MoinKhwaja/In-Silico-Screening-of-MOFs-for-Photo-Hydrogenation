#!/usr/bin/env python3
"""
R1-6 Phase 3 / Option D -- CDFT CO2 -> CO2- charge-transfer state (plan sec 4.4).

Per candidate, at the s1 (CO2-adsorbed) geometry, two HSE06+ADMM single-points:
  hse06_ref.inp : unconstrained ground state (closed-shell singlet)  -> E_ref
  cdft.inp      : Becke charge-constrained, -1 electron localized on the CO2
                  fragment, TRIPLET (mult 3 = CO2- doublet + framework+ doublet) -> E_cdft
  dE_CO2- = E_cdft - E_ref  = energy to put the photoexcited electron on CO2,
            compared against the sTDA S1 optical energy (photon budget).

NOTE vs plan: plan used MULTIPLICITY 2 + CHARGE 0, which is impossible for an
even-electron neutral framework. The CT state is a triplet (or BS singlet); we
use mult 3 per the spin decision.

STAGE-ONLY.  python3 generate_cdft.py [id ...]   (default: the 4 with s1 geom)
"""
import os, shutil, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CP2K_DATA = "/home/3/uh03203/Documents/cp2k/data"
DFT = os.path.abspath(os.path.join(HERE, "../../../DFT/complete_dft_input"))
CANDIDATES = ["9f8e842", "04c1119", "0e64acd", "52ef7e9",
              "91692c9", "07c07d3", "74ace65", "ea9f3ea"]

KIND = {
    "H": ("DZVP-MOLOPT-GTH", "GTH-PBE-q1", "cpFIT3"),
    "C": ("DZVP-MOLOPT-GTH", "GTH-PBE-q4", "cpFIT3"),
    "N": ("DZVP-MOLOPT-SR-GTH", "GTH-PBE-q5", "cpFIT3"),
    "O": ("DZVP-MOLOPT-GTH", "GTH-PBE-q6", "cpFIT3"),
    "F": ("DZVP-MOLOPT-GTH", "GTH-PBE-q7", "cpFIT3"),
    "Cl": ("DZVP-MOLOPT-SR-GTH", "GTH-PBE-q7", "cpFIT3"),
    "Mg": ("DZVP-MOLOPT-SR-GTH-q2", "GTH-PBE-q2", "cpFIT3"),
    "Al": ("DZVP-MOLOPT-SR-GTH", "GTH-PBE-q3", "cFIT9"),
    "Zn": ("DZVP-MOLOPT-SR-GTH", "GTH-PBE-q12", "cFIT12"),
    "Ni": ("DZVP-MOLOPT-SR-GTH", "GTH-PBE-q18", "cFIT13"),
}
# ea9f3ea (Ni) is open-shell; its s1 reference/CT multiplicities differ -- handle
# later. For now the 3 closed-shell candidates use singlet ref / triplet CT.
SPIN = {"9f8e842": (1, 3), "04c1119": (1, 3), "0e64acd": (1, 3), "52ef7e9": (1, 3),
        "91692c9": (1, 3), "07c07d3": (1, 3), "74ace65": (1, 3), "ea9f3ea": (13, 13)}

# Bragg-Slater atomic radii (Angstrom) for Becke ADJUST_SIZE -- needed so the
# size-adjusted partition gives physical fragment charges (neutral CO2 ~ 0,
# not +2.7 as with equal-size cells).
RADII = {"H": 0.35, "C": 0.70, "N": 0.65, "O": 0.60, "F": 0.50, "Cl": 1.00,
         "Mg": 1.50, "Al": 1.25, "Zn": 1.35, "Ni": 1.35, "S": 1.00}


def final_frame(p):
    L = open(p).read().splitlines(); na = int(L[0].split()[0]); blk = na + 2
    s = (len(L) // blk - 1) * blk
    el, xyz = [], []
    for ln in L[s + 2:s + 2 + na]:
        t = ln.split(); el.append(t[0]); xyz.append(list(map(float, t[1:4])))
    return el, np.array(xyz)


def co2_indices(el, xyz):
    """1-based [C, O, O] of the adsorbed CO2. The CO2 is appended as the LAST 3
    atoms in s1, so use those directly (robust against framework carboxylate
    carbons that also look CO2-like, e.g. in 04c1119). Sanity-checked."""
    n = len(el)
    last3 = [n - 3, n - 2, n - 1]
    syms = sorted(el[i] for i in last3)
    if syms == ["C", "O", "O"]:
        c = next(i for i in last3 if el[i] == "C")
        oo = [i for i in last3 if el[i] == "O"]
        if all(np.linalg.norm(xyz[c] - xyz[o]) < 1.6 for o in oo):
            return [c + 1, oo[0] + 1, oo[1] + 1]
    raise SystemExit(f"last 3 atoms are not a bonded CO2: {[el[i] for i in last3]}")


def subsys(present):
    out = [" &SUBSYS", "     &CELL", "        CELL_FILE_FORMAT CIF",
           "        CELL_FILE_NAME s0.cif", "     &END CELL", "",
           "     &TOPOLOGY", "       COORD_FILE_FORMAT XYZ",
           "       COORD_FILE_NAME s1_final.xyz", "       CONN_FILE_FORMAT OFF",
           "     &END TOPOLOGY", ""]
    for el in present:
        b, p, a = KIND[el]
        out += [f"    &KIND {el}", f"      ELEMENT      {el}",
                f"      BASIS_SET    {b}", f"      BASIS_SET AUX_FIT {a}",
                f"      POTENTIAL    {p}", "    &END KIND", ""]
    out += ["  &END SUBSYS", ""]
    return "\n".join(out)


def dft_head(uks, mult, project):
    spin = "    UKS  .TRUE.\n" if uks else ""
    return f"""&GLOBAL
  PROJECT_NAME {project}
  PRINT_LEVEL MEDIUM
  RUN_TYPE ENERGY
&END GLOBAL

&FORCE_EVAL
  METHOD Quickstep
  &DFT
    BASIS_SET_FILE_NAME {CP2K_DATA}/BASIS_MOLOPT_UCL
    BASIS_SET_FILE_NAME {CP2K_DATA}/BASIS_MOLOPT
    BASIS_SET_FILE_NAME {CP2K_DATA}/BASIS_ADMM_MOLOPT
    BASIS_SET_FILE_NAME {CP2K_DATA}/BASIS_ADMM
    POTENTIAL_FILE_NAME {CP2K_DATA}/GTH_POTENTIALS
{spin}    MULTIPLICITY {mult}
"""


MGRID_QS = """
    &MGRID
      CUTOFF 450
      REL_CUTOFF 60
      NGRIDS 4
    &END MGRID
"""

ADMM = """    &AUXILIARY_DENSITY_MATRIX_METHOD
      METHOD BASIS_PROJECTION
      ADMM_PURIFICATION_METHOD MO_DIAG
    &END AUXILIARY_DENSITY_MATRIX_METHOD
"""

SCF = """    &SCF
      SCF_GUESS ATOMIC
      EPS_SCF 1.0E-6
      MAX_SCF 100
      &OT
        MINIMIZER DIIS
        PRECONDITIONER FULL_SINGLE_INVERSE
      &END OT
      &OUTER_SCF
        EPS_SCF 1.0E-6
        MAX_SCF 50
      &END OUTER_SCF
    &END SCF
"""

XC = f"""    &XC
      &XC_FUNCTIONAL
        &PBE
          SCALE_X 0.0
          SCALE_C 1.0
        &END PBE
        &XWPBE
          SCALE_X -0.25
          SCALE_X0 1.0
          OMEGA 0.11
        &END XWPBE
      &END XC_FUNCTIONAL
      &HF
        &SCREENING
          EPS_SCHWARZ 1.0E-6
          SCREEN_ON_INITIAL_P TRUE
        &END SCREENING
        &INTERACTION_POTENTIAL
          POTENTIAL_TYPE SHORTRANGE
          OMEGA 0.11
        &END INTERACTION_POTENTIAL
        FRACTION 0.25
        &MEMORY
          MAX_MEMORY 2400
        &END MEMORY
      &END HF
      &vdW_POTENTIAL
        DISPERSION_FUNCTIONAL PAIR_POTENTIAL
        &PAIR_POTENTIAL
          TYPE DFTD3
          REFERENCE_FUNCTIONAL HSE06
          PARAMETER_FILE_NAME {CP2K_DATA}/dftd3.dat
          R_CUTOFF 10
        &END PAIR_POTENTIAL
      &END vdW_POTENTIAL
    &END XC
"""


def ref_inp(uks, mult):
    return (dft_head(uks, mult, "hse06_ref") + MGRID_QS +
            "    &QS\n      METHOD GPW\n      EPS_DEFAULT 1.0E-12\n    &END QS\n" +
            ADMM + SCF + XC +
            "  &END DFT\n\n  @INCLUDE 's1_admm.subsys'\n&END FORCE_EVAL\n")


def cdft_inp(mult, co2, present, target=-0.35):
    # target = q0 - 1 (q0 = neutral CO2 Becke charge ~+0.65 after size adjustment);
    # adds ~one electron rather than the over-reduced fixed -1.
    atoms = " ".join(str(i) for i in co2)
    radii = " ".join(f"{RADII[e]:.2f}" for e in present)   # one per KIND, subsys order
    qs = f"""    &QS
      METHOD GPW
      EPS_DEFAULT 1.0E-12
      &CDFT
        TYPE_OF_CONSTRAINT BECKE
        &OUTER_SCF
          TYPE CDFT_CONSTRAINT
          OPTIMIZER NEWTON
          BISECT_TRUST_COUNT 5
          EPS_SCF 1.0E-2
          MAX_SCF 20
          STEP_SIZE 1.0
          &CDFT_OPT
          &END CDFT_OPT
        &END OUTER_SCF
        &ATOM_GROUP
          ATOMS {atoms}
          COEFF 1.0 1.0 1.0
          CONSTRAINT_TYPE CHARGE
        &END ATOM_GROUP
        TARGET {target}
        STRENGTH 0.0
        &BECKE_CONSTRAINT
          ADJUST_SIZE TRUE
          ATOMIC_RADII {radii}
          CAVITY_CONFINE TRUE
          CAVITY_SHAPE VDW
          CUTOFF_TYPE GLOBAL
          GLOBAL_CUTOFF 2.5
          EPS_CAVITY 1.0E-6
        &END BECKE_CONSTRAINT
      &END CDFT
    &END QS
"""
    return (dft_head(True, mult, "cdft") + MGRID_QS + qs + ADMM + SCF + XC +
            "  &END DFT\n\n  @INCLUDE 's1_admm.subsys'\n&END FORCE_EVAL\n")


def job(name, inp, out):
    return (f"#!/bin/sh\n#$ -cwd\n# node_q x 1\n#$ -l node_q=1\n#$ -l h_rt=23:00:00\n"
            f"#$ -N {name}\n#$ -m be\n#$ -M khwaja.m.aa@m.titech.ac.jp\n\n"
            f"module load cp2k\nmpirun -np 4 cp2k.psmp -i {inp} -o {out}\n")


def main():
    ids = sys.argv[1:] or CANDIDATES
    for cid in ids:
        sub = "input/" if os.path.exists(os.path.join(DFT, cid, "input", "s1-pos-1.xyz")) else ""
        src = os.path.join(DFT, cid, sub)
        el, xyz = final_frame(os.path.join(src, "s1-pos-1.xyz"))
        co2 = co2_indices(el, xyz)
        rundir = os.path.join(HERE, "runs", cid, "optD_cdft")
        os.makedirs(rundir, exist_ok=True)
        with open(os.path.join(rundir, "s1_final.xyz"), "w") as fh:
            fh.write(f"{len(el)}\nrelaxed s1 (CO2-adsorbed) {cid}\n")
            fh.write("\n".join(f"{e}  {x[0]:.8f} {x[1]:.8f} {x[2]:.8f}" for e, x in zip(el, xyz)) + "\n")
        shutil.copyfile(os.path.join(src, "s0.cif"), os.path.join(rundir, "s0.cif"))
        present = []
        for e in el:
            if e not in present:
                present.append(e)
        open(os.path.join(rundir, "s1_admm.subsys"), "w").write(subsys(present))
        ref_m, cdft_m = SPIN[cid]
        open(os.path.join(rundir, "hse06_ref.inp"), "w").write(ref_inp(cid == "ea9f3ea", ref_m))
        open(os.path.join(rundir, "cdft.inp"), "w").write(cdft_inp(cdft_m, co2, present))
        open(os.path.join(rundir, "job_ref.sh"), "w").write(job(f"r16D_{cid}_ref", "hse06_ref.inp", "hse06_ref.out"))
        open(os.path.join(rundir, "job_cdft.sh"), "w").write(job(f"r16D_{cid}_cdft", "cdft.inp", "cdft.out"))
        open(os.path.join(rundir, "co2_atom_indices.txt"), "w").write(f"C O O (1-based): {co2}\n")
        print(f"  {cid}: {len(el)} atoms, CO2 atoms {co2}, ref m={ref_m} cdft m={cdft_m}")
    print("\nSTAGE-ONLY: nothing submitted.")


if __name__ == "__main__":
    main()
