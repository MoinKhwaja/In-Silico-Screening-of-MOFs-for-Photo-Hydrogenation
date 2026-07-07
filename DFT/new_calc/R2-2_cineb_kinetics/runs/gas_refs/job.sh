#!/bin/sh
#$ -cwd
#$ -l node_q=1
#$ -l h_rt=23:00:00
#$ -N gasrefs_52ef7e9
#$ -m be
#$ -M khwaja.m.aa@m.titech.ac.jp
module load cp2k
mpirun -np 12 cp2k.psmp -i sp_H2.inp  -o sp_H2.out
mpirun -np 12 cp2k.psmp -i sp_CO2.inp -o sp_CO2.out
mpirun -np 12 cp2k.psmp -i sp_H2O.inp -o sp_H2O.out
