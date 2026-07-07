#!/bin/sh
#$ -cwd
#$ -l node_q=1
#$ -l h_rt=23:00:00
#$ -N r19_ea9f3ea_s1ref_rs
#$ -m be
#$ -M khwaja.m.aa@m.titech.ac.jp

# Restart of the UKS mult-13 native-s1 reference geo-opt that hit the 23 h
# wall at BFGS step ~64 (gradient 0.008-0.034 vs 0.003 target).
# geoopt-1.restart embeds the step-58 coordinates + BFGS Hessian restart;
# SCF_GUESS RESTART picks up geoopt-RESTART.wfn.
module load cp2k
mpirun -np 24 cp2k.psmp -i geoopt-1.restart -o geoopt_restart1.out
