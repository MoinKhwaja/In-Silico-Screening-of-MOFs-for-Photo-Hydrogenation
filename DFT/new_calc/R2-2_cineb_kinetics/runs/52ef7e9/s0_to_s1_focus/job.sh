#!/bin/sh
#$ -cwd
# node_q x 1  (TSUBAME 4.0 quarter node = 48 cores)
#$ -l node_q=1
#$ -l h_rt=23:00:00
#$ -N neb_52ef7e9_s0s1focus
#$ -m be
#$ -M khwaja.m.aa@m.titech.ac.jp

# Submit with:  qsub -g tga-harada job.sh
# (the -g group is required, else jobs hit the 3-min trial-run h_rt cap)

module load cp2k

# CI-NEB parallelises over replicas: total MPI ranks = NPROC_REP * NUMBER_OF_REPLICA
#   NUMBER_OF_REPLICA = 7, NPROC_REP = 4  ->  28 ranks (4 ranks/image, as production)
mpirun -np 36 cp2k.psmp -i cineb.inp -o cineb.out
