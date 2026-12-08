#!/bin/bash
#SBATCH --account=anakano_429
#SBATCH --partition=main
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=carc_%j.out




module purge
module load gcc/13.3.0

export CC=gcc
hostname
lscpu | grep -E "Model name|^CPU\(s\)|Thread|Socket"
gcc --version | head -1

for s in static dynamic,64; do
    OMP_SCHEDULE=$s PAUSE=0 bash scripts/scaling.sh 100000000 5 carc16_${s%%,*}
done