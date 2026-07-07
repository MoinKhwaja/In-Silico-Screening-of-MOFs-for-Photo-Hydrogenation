#!/bin/sh
#$ -cwd
#$ -l node_q=1
#$ -l h_rt=23:00:00
#$ -N geo_07c07d3_s4_to_s5_intermediate
#$ -m be
#$ -M khwaja.m.aa@m.titech.ac.jp
module load cp2k
mpirun -np 48 cp2k.psmp -i geoopt.inp -o geoopt.out
