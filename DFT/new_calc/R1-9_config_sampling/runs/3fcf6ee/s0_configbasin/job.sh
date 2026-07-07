#!/bin/sh
#$ -cwd
#$ -l node_q=1
#$ -l h_rt=23:00:00
#$ -N r19b_3fcf6ee_bare_o_down
#$ -m be
#$ -M khwaja.m.aa@m.titech.ac.jp
module load cp2k
mpirun -np 36 cp2k.psmp -i geoopt.inp -o geoopt.out
