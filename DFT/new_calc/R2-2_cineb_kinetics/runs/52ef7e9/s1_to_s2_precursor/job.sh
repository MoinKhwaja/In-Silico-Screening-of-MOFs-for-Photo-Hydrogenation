#!/bin/sh
#$ -cwd
# node_q x 1  (TSUBAME 4.0 quarter node = 48 cores)
#$ -l node_q=1
#$ -l h_rt=23:00:00
#$ -N geo_52ef7e9_s1tos2prec
#$ -m be
#$ -M khwaja.m.aa@m.titech.ac.jp

# Submit with:  qsub -g tga-harada job.sh

module load cp2k
mpirun -np 24 cp2k.psmp -i geoopt.inp -o geoopt.out
