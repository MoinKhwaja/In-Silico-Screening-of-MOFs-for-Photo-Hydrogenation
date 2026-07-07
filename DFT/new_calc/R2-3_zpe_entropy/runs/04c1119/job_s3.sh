#!/bin/sh
#$ -cwd
#$ -l node_q=1
#$ -l h_rt=23:00:00
#$ -N r23_04c1119_s3
#$ -m be
#$ -M khwaja.m.aa@m.titech.ac.jp
module load cp2k
echo "=== s3 @ $(date) ==="
mpirun -np 4 cp2k.psmp -i s3_freq.inp -o s3_freq.out
