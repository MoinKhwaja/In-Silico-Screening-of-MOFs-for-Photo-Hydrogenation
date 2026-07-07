#!/bin/sh
#$ -cwd
#$ -l node_q=1
#$ -l h_rt=23:00:00
#$ -N r22ts_91692c9_Rs4s5
#$ -m be
#$ -M khwaja.m.aa@m.titech.ac.jp

# Reactant-endpoint partial-Hessian for the s4_to_s5_band band (replica 1 minimum).
# SCF restarts from the climbing replica's converged band wavefunction.
module load cp2k
mpirun -np 24 cp2k.psmp -i react_freq.inp -o react_freq.out
