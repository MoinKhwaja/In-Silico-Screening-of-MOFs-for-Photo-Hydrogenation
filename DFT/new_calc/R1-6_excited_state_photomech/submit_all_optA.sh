#!/bin/sh
# R1-6 Phase 1 / Option A — submit HSE06+ADMM band-edge single-points.
# Run from this directory:  bash submit_all_optA.sh
#
# 7 of the 8 final candidates (converged PBE ground state already exists).
# NOTE: 04c1119 (Zn-IRMOF-10) is 428 atoms -- the hybrid SCF long tail; a single
# 23h node slot may not be enough. Watch it and resubmit (SCF_GUESS RESTART will
# pick up the hse06_sp-RESTART.wfn) or give it more parallelism if it times out.
for id in 9f8e842 04c1119 0e64acd 52ef7e9 91692c9 07c07d3 74ace65 ea9f3ea; do
  d="runs/${id}/optA_hybrid_singlepoint"
  if [ -f "$d/hse06_sp.inp" ]; then
    ( cd "$d" && qsub -g tga-harada job_optA.sh )   # -g group required (else 3-min trial cap)
  else
    echo "SKIP $id — not staged ($d/hse06_sp.inp missing)"
  fi
done

# Mg-MOF-74 (9f8e842): its ground-state geo-opt (job 7880585) converged 2026-06-05
# and its Option A is now staged like the others (included in the loop above).
# History of that two-step bootstrap is in runs/9f8e842/README.md.
