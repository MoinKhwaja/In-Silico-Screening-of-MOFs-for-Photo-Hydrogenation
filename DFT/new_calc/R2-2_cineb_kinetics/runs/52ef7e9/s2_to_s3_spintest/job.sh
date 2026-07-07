#!/bin/sh
#$ -cwd
#$ -l node_q=1
#$ -l h_rt=23:00:00
#$ -N spin_52ef7e9_s2s3TS
#$ -m be
#$ -M khwaja.m.aa@m.titech.ac.jp

# Submit with:  qsub -g tga-harada job.sh
module load cp2k

# Same TS geometry, two electronic-structure treatments:
mpirun -np 24 cp2k.psmp -i sp_rks.inp  -o sp_rks.out    # restricted closed-shell singlet (band setup)
mpirun -np 24 cp2k.psmp -i sp_uks3.inp -o sp_uks3.out   # UKS triplet (open-shell probe)
