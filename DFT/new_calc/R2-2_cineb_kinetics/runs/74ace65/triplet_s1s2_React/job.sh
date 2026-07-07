#!/bin/sh
#$ -cwd
#$ -l node_q=1
#$ -l h_rt=23:00:00
#$ -N trip_74ace65_s1s2_React
#$ -m be
#$ -M khwaja.m.aa@m.titech.ac.jp
module load cp2k
mpirun -np 24 cp2k.psmp -i geoopt.inp -o geoopt.out
