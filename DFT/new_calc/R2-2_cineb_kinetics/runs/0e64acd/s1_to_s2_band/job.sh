#!/bin/sh
#$ -cwd
#$ -l node_q=1
#$ -l h_rt=23:00:00
#$ -N neb_0e64acd_s1_to_s2
#$ -m be
#$ -M khwaja.m.aa@m.titech.ac.jp
module load cp2k
mpirun -np 45 cp2k.psmp -i cineb.inp -o cineb.out
