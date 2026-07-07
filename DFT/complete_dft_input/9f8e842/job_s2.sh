#!/bin/sh
#$ -cwd
#$ -l node_q=1
#$ -l h_rt=23:00:00
#$ -N mgref_9f8e842_s2
#$ -m be
#$ -M khwaja.m.aa@m.titech.ac.jp
module load cp2k
mpirun -np 24 cp2k.psmp -i s2.inp -o s2.out
