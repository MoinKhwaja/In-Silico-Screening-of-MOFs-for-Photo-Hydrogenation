#!/bin/sh
#$ -cwd
#$ -l node_q=1
#$ -l h_rt=23:00:00
#$ -N CThse_52ef7e9
#$ -m be
#$ -M khwaja.m.aa@m.titech.ac.jp
module load cp2k
mpirun -np 24 cp2k.psmp -i hse06_ct.inp -o hse06_ct.out
