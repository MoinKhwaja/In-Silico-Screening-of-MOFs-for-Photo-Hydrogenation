# 9f8e842 (Mg-MOF-74) — Option A is a TWO-STEP job  [DONE 2026-06-05]

> STATUS: Step 1 (geo-opt, job 7880585) converged; outputs were promoted into
> `DFT/complete_dft_input/9f8e842/` and Step 2 (Option A) is staged at
> `runs/9f8e842/optA_hybrid_singlepoint/`. The notes below are kept as the record
> of how this bootstrap was done.


Unlike the other R1-6 candidates, Mg-MOF-74 has **no converged PBE ground state**
in `DFT/complete_dft_input/9f8e842/` (only `s0.cif` + the s1–s5 adsorbed states
exist). So Option A (HSE06 single-point) cannot run yet — it needs a relaxed
geometry and a PBE wavefunction to restart from.

## Step 1 — ground-state PBE-D3 geo-opt  (`s0_geoopt/`)
Standard PBE-D3 GEO_OPT, identical settings to the other candidates' s0 runs
(adapted from `complete_dft_input/9f8e842/s1.inp`). 72 atoms (Mg6 C36 H12 O18).

```
cd s0_geoopt
qsub -g tga-harada job_s0.sh        # produces s0-pos-1.xyz and s0-RESTART.wfn
```

## Step 2 — stage + run Option A
Once Step 1 has converged, promote its outputs so the generator can see them,
then regenerate:

```
cp s0_geoopt/s0-pos-1.xyz   ../../../../DFT/complete_dft_input/9f8e842/
cp s0_geoopt/s0-RESTART.wfn ../../../../DFT/complete_dft_input/9f8e842/
# add '9f8e842': dict(uks=False, mult=1)  to CANDIDATES in generate_optA.py
python3 ../../generate_optA.py
```

Mg-MOF-74 is closed-shell → RKS, MULTIPLICITY 1. Its AUX_FIT bases (Mg/C/H/O ->
cpFIT3) are already in the generator's KIND table.
