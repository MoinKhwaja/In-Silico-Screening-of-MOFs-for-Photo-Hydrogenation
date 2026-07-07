#!/bin/sh
#$ -cwd
#$ -l node_q=1
#$ -l h_rt=23:00:00
#$ -N chk_52ef7e9_s2s3R5R8
#$ -m be
#$ -M khwaja.m.aa@m.titech.ac.jp
module load cp2k
mpirun -np 24 cp2k.psmp -i sp_R5_rks.inp  -o sp_R5_rks.out
mpirun -np 24 cp2k.psmp -i sp_R5_uks3.inp -o sp_R5_uks3.out
mpirun -np 24 cp2k.psmp -i sp_R8_rks.inp  -o sp_R8_rks.out
mpirun -np 24 cp2k.psmp -i sp_R8_uks3.inp -o sp_R8_uks3.out
