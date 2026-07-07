#!/bin/sh
#$ -cwd
#$ -l node_q=1
#$ -l h_rt=23:00:00
#$ -N r23_9f_s5
#$ -m be
#$ -M khwaja.m.aa@m.titech.ac.jp

module load cp2k
echo "=== s5_freq @ $(date) ==="
mpirun -np 24 cp2k.psmp -i s5_freq.inp -o s5_freq.out
echo "=== done @ $(date) ==="
