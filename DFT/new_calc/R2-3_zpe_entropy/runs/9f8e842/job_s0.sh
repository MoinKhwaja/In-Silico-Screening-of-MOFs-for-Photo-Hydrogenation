#!/bin/sh
#$ -cwd
#$ -l node_f=1
#$ -l h_rt=12:00:00
#$ -N r23_9f_s0
#$ -m be
#$ -M khwaja.m.aa@m.titech.ac.jp

module load cp2k
echo "=== s0_freq @ $(date) ==="
mpirun -np 4 cp2k.psmp -i s0_freq.inp -o s0_freq.out
echo "=== done @ $(date) ==="
