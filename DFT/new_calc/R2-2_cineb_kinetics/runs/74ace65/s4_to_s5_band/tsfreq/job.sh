#!/bin/sh
#$ -cwd
#$ -l node_q=1
#$ -l h_rt=23:00:00
#$ -N r22ts_74ace65_s4s5
#$ -m be
#$ -M khwaja.m.aa@m.titech.ac.jp

# TS partial-Hessian on the s4_to_s5_band climbing image (replica 6).
# SCF restarts from the climbing replica's converged band wavefunction.
module load cp2k
mpirun -np 24 cp2k.psmp -i ts_freq.inp -o ts_freq.out
