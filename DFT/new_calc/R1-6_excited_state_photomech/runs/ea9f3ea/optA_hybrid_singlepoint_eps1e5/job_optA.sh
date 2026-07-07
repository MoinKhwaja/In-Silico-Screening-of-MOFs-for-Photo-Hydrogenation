#!/bin/sh
#$ -cwd
# node_q x 1
#$ -l node_q=1
#$ -l h_rt=23:00:00
#$ -N r16A_ea9f3ea_e5
#$ -m be
#$ -M khwaja.m.aa@m.titech.ac.jp

module load cp2k
mpirun -np 4 cp2k.psmp -i hse06_sp.inp -o hse06_sp.out
