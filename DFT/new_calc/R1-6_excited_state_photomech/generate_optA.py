#!/usr/bin/env python3
"""
R1-6 Phase 1 / Option A generator
==================================
Stages HSE06 + ADMM single-point band-edge inputs on top of the existing
PBE-D3 relaxed ground states, per Review_one/R1-6_implementation_plan.md sec 4.1.

STAGE-ONLY: this writes inputs/subsys/job scripts. It does NOT submit anything.
Run from this directory:  python3 generate_optA.py

What it produces, per candidate, under  runs/<id>/optA_hybrid_singlepoint/ :
  - s0.cif              cell (copied from complete_dft_input/<id>)
  - s0_final.xyz        the *relaxed* ground-state geometry = last frame of
                        complete_dft_input/<id>/s0-pos-1.xyz
  - s0_admm.subsys      minimal &SUBSYS: only the KINDs actually present, each
                        carrying the optimized primary basis + an AUX_FIT basis
  - hse06_sp.inp        the Option A single-point (RUN_TYPE ENERGY)
  - job_optA.sh         TSUBAME Grid-Engine submit script (qsub -g tga-harada job_optA.sh)

Basis decisions (see R1-6 plan sec 4.1 "Per-KIND ADMM basis specification";
the plan's literal cFIT3/cFIT4 do NOT exist for the metals in this CP2K data
tree, so the choices below are grounded in what BASIS_ADMM* actually contain):

  Primary  : DZVP-MOLOPT-(SR)-GTH  -- unchanged from s0.subsys (already optimized)
  AUX_FIT  : light non-metals (H,C,N,O,F,Cl,Mg) -> cpFIT3   [BASIS_ADMM]
             Al -> cFIT9 , Zn -> cFIT12 , Ni -> cFIT13       [BASIS_ADMM_MOLOPT,
             the UCL "Auxiliary Basis Sets Optimised from Molecular Calculations";
             largest/most-complete fit, since metal d-states dominate the
             frontier orbitals these band edges depend on]

The WFN restart (PBE -> HSE06 initial guess) is referenced by relative path back
into DFT/complete_dft_input/<id>/s0-RESTART.wfn (no large binary is copied).
"""

import os
import shutil

HERE = os.path.dirname(os.path.abspath(__file__))
# repo-root-relative location of the converged PBE ground states
DFT_REL_FROM_RUNDIR = "../../../../../../DFT/complete_dft_input"   # from runs/<id>/optA_hybrid_singlepoint/
DFT_ABS = os.path.abspath(os.path.join(HERE, "../../../DFT/complete_dft_input"))
CP2K_DATA = "/home/3/uh03203/Documents/cp2k/data"

# --- per-element primary basis / potential (from the master s0.subsys) + AUX_FIT ---
KIND = {
    "H":  ("DZVP-MOLOPT-GTH",        "GTH-PBE-q1",  "cpFIT3"),
    "C":  ("DZVP-MOLOPT-GTH",        "GTH-PBE-q4",  "cpFIT3"),
    "N":  ("DZVP-MOLOPT-SR-GTH",     "GTH-PBE-q5",  "cpFIT3"),
    "O":  ("DZVP-MOLOPT-GTH",        "GTH-PBE-q6",  "cpFIT3"),
    "F":  ("DZVP-MOLOPT-GTH",        "GTH-PBE-q7",  "cpFIT3"),
    "Cl": ("DZVP-MOLOPT-SR-GTH",     "GTH-PBE-q7",  "cpFIT3"),
    "Mg": ("DZVP-MOLOPT-SR-GTH-q2",  "GTH-PBE-q2",  "cpFIT3"),
    "Al": ("DZVP-MOLOPT-SR-GTH",     "GTH-PBE-q3",  "cFIT9"),
    "Zn": ("DZVP-MOLOPT-SR-GTH",     "GTH-PBE-q12", "cFIT12"),
    "Ni": ("DZVP-MOLOPT-SR-GTH",     "GTH-PBE-q18", "cFIT13"),
}

# The 8 final candidates (manuscript Table 1). Phase 1 / Option A runs on ALL of
# them (plan sec 5 + sec 10 self-check item 1 = "8 rows, one per final candidate").
# The 4-material subset in plan sec 2 is only for the pricier Options B/C/D/E.
#
# candidate -> spin treatment for the Option A single-point.
# (ea9f3ea = Ni-MOF-74 is open-shell; mirror the converged R1-3 spin state.
#  All others are closed-shell d10 / main-group -> RKS, multiplicity 1.)
# 9f8e842 (Mg-MOF-74): its PBE-D3 s0 geo-opt (job 7880585) converged 2026-06-05;
# outputs were promoted into complete_dft_input/9f8e842/, so it is now a normal entry.
#
# Optional "src" overrides where the s0 geometry+wfn are read from. ea9f3ea MUST
# use the R1-3 spin-polarized ground state: CP2K cannot restart a UKS (LSD) calc
# from the original closed-shell (RKS/LDA) screening wfn unless multiplicity=1.
# Both the UKS-relaxed geometry and the UKS wfn come from R1-3.
R13_EA = os.path.join(HERE, "..", "R1-3_spin_polarization", "inputs", "ea9f3ea")
R13_EA_REL = "../../../../R1-3_spin_polarization/inputs/ea9f3ea"   # from runs/<id>/optA_hybrid_singlepoint/

CANDIDATES = {
    "9f8e842": dict(uks=False, mult=1),   # Mg-MOF-74 (synthesized anchor)
    "04c1119": dict(uks=False, mult=1),   # Zn-IRMOF-10 (synthesized; 428 atoms - long tail)
    "0e64acd": dict(uks=False, mult=1),   # Al framework (assets under <id>/input/)
    "52ef7e9": dict(uks=False, mult=1),   # Al, azobenzene-dicarboxylate
    "91692c9": dict(uks=False, mult=1),   # Al, fluorinated framework
    "07c07d3": dict(uks=False, mult=1),   # Zn, biphenyl paddle-wheel (nbo)
    "74ace65": dict(uks=False, mult=1),   # Zn, halogenated pyrazole
    "ea9f3ea": dict(uks=True,  mult=13,   # Ni-MOF-74 (open-shell; R1-3 spin)
                    src_abs=R13_EA, src_rel=R13_EA_REL),
}


def s0_subpath(cid):
    """Some candidates keep their converged s0 assets directly under
    complete_dft_input/<id>/, others under <id>/input/. Return '' or 'input'."""
    if os.path.exists(os.path.join(DFT_ABS, cid, "s0-pos-1.xyz")):
        return ""
    if os.path.exists(os.path.join(DFT_ABS, cid, "input", "s0-pos-1.xyz")):
        return "input"
    raise SystemExit(f"No converged s0-pos-1.xyz found for {cid} "
                     f"(checked {cid}/ and {cid}/input/)")


def final_frame(xyz_path):
    """Return (natoms, list_of_atom_lines) for the LAST frame of a multi-frame
    CP2K *-pos-1.xyz trajectory."""
    with open(xyz_path) as fh:
        lines = fh.read().splitlines()
    natoms = int(lines[0].split()[0])
    block = natoms + 2
    nframes = len(lines) // block
    start = (nframes - 1) * block
    atom_lines = lines[start + 2: start + 2 + natoms]
    return natoms, atom_lines


def elements_in(atom_lines):
    seen = []
    for ln in atom_lines:
        el = ln.split()[0]
        if el not in seen:
            seen.append(el)
    return seen


def write_subsys(path, present):
    out = [" &SUBSYS",
           "     &CELL",
           "        CELL_FILE_FORMAT CIF",
           "        CELL_FILE_NAME s0.cif",
           "     &END CELL",
           "",
           "     &TOPOLOGY",
           "       COORD_FILE_FORMAT XYZ",
           "       COORD_FILE_NAME s0_final.xyz",
           "       CONN_FILE_FORMAT OFF",
           "     &END TOPOLOGY",
           ""]
    for el in present:
        if el not in KIND:
            raise SystemExit("No basis/AUX_FIT mapping for element %r" % el)
        basis, pot, aux = KIND[el]
        out += [f"    &KIND {el}",
                f"      ELEMENT      {el}",
                f"      BASIS_SET    {basis}",
                f"      BASIS_SET AUX_FIT {aux}",
                f"      POTENTIAL    {pot}",
                "    &END KIND",
                ""]
    out += ["  &END SUBSYS", ""]
    with open(path, "w") as fh:
        fh.write("\n".join(out))


def write_inp(path, cid, uks, mult, wfn):
    spin = ("    UKS  .TRUE.\n" if uks else "")
    inp = f"""&GLOBAL
  PROJECT_NAME hse06_sp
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
    WFN_RESTART_FILE_NAME {wfn}
{spin}    MULTIPLICITY {mult}

    &MGRID
      CUTOFF 450
      REL_CUTOFF 60
      NGRIDS 4
    &END MGRID

    &QS
      METHOD GPW
      EPS_DEFAULT 1.0E-12
    &END QS

    &AUXILIARY_DENSITY_MATRIX_METHOD
      METHOD BASIS_PROJECTION
      ADMM_PURIFICATION_METHOD MO_DIAG
    &END AUXILIARY_DENSITY_MATRIX_METHOD

    &SCF
      SCF_GUESS RESTART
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

    &XC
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

    &PRINT
      &MO_CUBES
        NHOMO 1
        NLUMO 1
        WRITE_CUBE FALSE
      &END MO_CUBES
      &V_HARTREE_CUBE
        STRIDE 2 2 2
      &END V_HARTREE_CUBE
      &E_DENSITY_CUBE
        STRIDE 2 2 2
      &END E_DENSITY_CUBE
    &END PRINT
  &END DFT

  @INCLUDE 's0_admm.subsys'
&END FORCE_EVAL
"""
    with open(path, "w") as fh:
        fh.write(inp)


def write_job(path, cid):
    job = f"""#!/bin/sh
#$ -cwd
# node_q x 1
#$ -l node_q=1
#$ -l h_rt=23:00:00
#$ -N r16A_{cid}
#$ -m be
#$ -M khwaja.m.aa@m.titech.ac.jp

module load cp2k
mpirun -np 4 cp2k.psmp -i hse06_sp.inp -o hse06_sp.out
"""
    with open(path, "w") as fh:
        fh.write(job)


def main():
    made = []
    for cid, spin in CANDIDATES.items():
        if spin.get("src_abs"):                     # per-candidate source override
            src = spin["src_abs"]
            wfn_rel = f"{spin['src_rel']}/s0-RESTART.wfn"
        else:
            sub = s0_subpath(cid)                   # '' or 'input'
            src = os.path.join(DFT_ABS, cid, sub)
            wfn_rel = "/".join(x for x in (DFT_REL_FROM_RUNDIR, cid, sub, "s0-RESTART.wfn") if x)
        pos = os.path.join(src, "s0-pos-1.xyz")
        cif = os.path.join(src, "s0.cif")
        wfn = os.path.join(src, "s0-RESTART.wfn")
        for p in (pos, cif, wfn):
            if not os.path.exists(p):
                raise SystemExit(f"MISSING prerequisite for {cid}: {p}")

        rundir = os.path.join(HERE, "runs", cid, "optA_hybrid_singlepoint")
        os.makedirs(rundir, exist_ok=True)

        natoms, atom_lines = final_frame(pos)
        with open(os.path.join(rundir, "s0_final.xyz"), "w") as fh:
            fh.write(f"{natoms}\n")
            fh.write(f"relaxed PBE-D3 ground state of {cid} (final frame of s0-pos-1.xyz)\n")
            fh.write("\n".join(atom_lines) + "\n")

        shutil.copyfile(cif, os.path.join(rundir, "s0.cif"))
        present = elements_in(atom_lines)
        write_subsys(os.path.join(rundir, "s0_admm.subsys"), present)
        write_inp(os.path.join(rundir, "hse06_sp.inp"), cid, spin["uks"], spin["mult"], wfn_rel)
        write_job(os.path.join(rundir, "job_optA.sh"), cid)
        made.append((cid, natoms, present, spin))

    print("Staged Option A (HSE06+ADMM single-point) for:")
    for cid, natoms, present, spin in made:
        tag = f"UKS m={spin['mult']}" if spin["uks"] else "RKS"
        print(f"  {cid:8s} {natoms:>4d} atoms  [{' '.join(present)}]  {tag}")
    print("\nSTAGE-ONLY: nothing submitted. Review, then `bash submit_all_optA.sh`.")


if __name__ == "__main__":
    main()
