#!/bin/bash
#SBATCH --account=<project_id>
#SBATCH --partition=main
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=00:15:00
#SBATCH --output=carc_test_%j.out

module purge
module load gcc/<version>

export CC=gcc
hostname
lscpu | grep -E "Model name|^CPU\(s\)|Thread|Socket"
gcc --version | head -1

PAUSE=0 bash scripts/scaling.sh 20000000 1 carctest