#!/bin/sh
#$ -cwd
#$ -l node_q=1
#$ -l h_rt=23:00:00
#$ -N s3rs_58f416c
#$ -m be
#$ -M khwaja.m.aa@m.titech.ac.jp

# Restart of the original-campaign s3 geo-opt that was walltime-killed at
# BFGS step ~15 (energy ~37 eV above s2 -> Table S5 row was garbage).
# s3-1.restart embeds current coords + BFGS state; SCF_GUESS RESTART
# picks up s3-RESTART.wfn.
module load cp2k
mpirun -np 48 cp2k.psmp -i s3-1.restart -o s3_restart1.out
