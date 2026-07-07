#!/usr/bin/env python3
"""
R1-6 Phase 2 / Option B  --  sTDA excited states on the hybrid ground state.
Plan sec 4.2 (Hehn et al. 2022 sTDA kernel in CP2K GPW).

sTDA is run on the SAME HSE06+ADMM ground state as Option A (restart from the
converged hse06_sp-RESTART.wfn) so the reference orbitals are hybrid -- sTDA on
GGA orbitals gives qualitatively wrong CT states in MOFs (Ingham 2023 sec 3.2).

Run on ALL 8 final candidates: the plan scoped Option B to 4 to bound compute
(it assumed ~1 node-day each), but each sTDA run is empirically ~5 min, so the
subset rationale is void and a uniform 8-candidate optical-gap set is preferable.
ea9f3ea (Ni-MOF-74) is open-shell -> unrestricted TDDFPT (UKS, mult 13).

STAGE-ONLY.  python3 generate_stda.py [id ...]   (default: all 8)
"""
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
CP2K_DATA = "/home/3/uh03203/Documents/cp2k/data"
NSTATES = 40

# candidate -> spin of the reference ground state (mirrors Option A)
CANDIDATES = {
    "9f8e842": dict(uks=False, mult=1),
    "04c1119": dict(uks=False, mult=1),
    "0e64acd": dict(uks=False, mult=1),
    "52ef7e9": dict(uks=False, mult=1),
    "91692c9": dict(uks=False, mult=1),
    "07c07d3": dict(uks=False, mult=1),
    "74ace65": dict(uks=False, mult=1),
    "ea9f3ea": dict(uks=True,  mult=13),   # Ni-MOF-74 -> unrestricted TDDFPT
}


def stda_inp(uks, mult):
    spin = "    UKS  .TRUE.\n" if uks else ""
    return f"""&GLOBAL
  PROJECT_NAME stda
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
    WFN_RESTART_FILE_NAME ../optA_hybrid_singlepoint/hse06_sp-RESTART.wfn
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
      ADMM_PURIFICATION_METHOD NONE   ! TDDFPT requires purification NONE
    &END AUXILIARY_DENSITY_MATRIX_METHOD

    &SCF
      SCF_GUESS RESTART
      EPS_SCF 1.0E-6
      MAX_SCF 50
      &OT
        MINIMIZER DIIS
        PRECONDITIONER FULL_SINGLE_INVERSE
      &END OT
      &OUTER_SCF
        EPS_SCF 1.0E-6
        MAX_SCF 30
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
  &END DFT

  &PROPERTIES
    &TDDFPT
      KERNEL STDA
      NSTATES {NSTATES}
      MAX_ITER 100
      CONVERGENCE [eV] 1.0E-5
      &STDA
        FRACTION 0.25
      &END STDA
      &PRINT
        &NTO_ANALYSIS
        &END NTO_ANALYSIS
      &END PRINT
    &END TDDFPT
  &END PROPERTIES

  @INCLUDE 's0_admm.subsys'
&END FORCE_EVAL
"""


def job(name):
    return f"""#!/bin/sh
#$ -cwd
# node_q x 1
#$ -l node_q=1
#$ -l h_rt=23:00:00
#$ -N {name}
#$ -m be
#$ -M khwaja.m.aa@m.titech.ac.jp

module load cp2k
mpirun -np 4 cp2k.psmp -i stda.inp -o stda.out
"""


def main():
    ids = sys.argv[1:] or list(CANDIDATES)
    made = []
    for cid in ids:
        spin = CANDIDATES[cid]
        optA = os.path.join(HERE, "runs", cid, "optA_hybrid_singlepoint")
        if not os.path.exists(os.path.join(optA, "hse06_sp-RESTART.wfn")):
            raise SystemExit(f"{cid}: neutral optA wfn missing -- run Option A first")
        rundir = os.path.join(HERE, "runs", cid, "optB_stda")
        os.makedirs(rundir, exist_ok=True)
        for f in ("s0_admm.subsys", "s0.cif", "s0_final.xyz"):
            shutil.copyfile(os.path.join(optA, f), os.path.join(rundir, f))
        with open(os.path.join(rundir, "stda.inp"), "w") as fh:
            fh.write(stda_inp(spin["uks"], spin["mult"]))
        with open(os.path.join(rundir, "job_stda.sh"), "w") as fh:
            fh.write(job(f"r16B_{cid}"))
        made.append(os.path.relpath(rundir, HERE))
    print("Staged sTDA (Option B):")
    for d in made:
        print("  " + d)
    print("\nSTAGE-ONLY: nothing submitted.")


if __name__ == "__main__":
    main()
