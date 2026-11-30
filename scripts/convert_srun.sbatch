#!/bin/bash
# Minimal multi-node conversion: srun -> one MPI rank per task -> sdf2opmd.
#   sbatch scripts/convert_srun.sbatch
#   sbatch --nodes=2 --export=ALL,PAT='0000.sdf' scripts/convert_srun.sbatch
#SBATCH --job-name=sdf2opmd
#SBATCH --nodes=4
#SBATCH --ntasks-per-node=32
#SBATCH --cpus-per-task=1
#SBATCH --time=08:00:00
#SBATCH --partition=long
#SBATCH --output=sdf2opmd_%j.out
#SBATCH --error=sdf2opmd_%j.err
set -euo pipefail

export CONT=${CONT:-/lustre/rz/dbertini2/mpiio_evolve/container/plasma_pp.sif}
export APPTAINER_BINDPATH=${APPTAINER_BINDPATH:-/lustre/rz}
export APPTAINER_CONFIGDIR=/tmp/$USER

A=${A:-/lustre/rz/dbertini/io-tests/sdf/sdf2opmd}
DATA=${DATA:-$A/../lwfa/data}                 # SDF dumps
OUT=${OUT:-$A/../opmd}                        # openPMD series (shared FS!)
PAT=${PAT:-'00[1-9][0-9].sdf'}                # files to convert

mkdir -p "$OUT"
# one container start per node first: without this, 32 cold image mounts per
# node race each other and the world dies (observed on Orion)
srun --ntasks="$SLURM_NNODES" --ntasks-per-node=1 apptainer exec "$CONT" true

srun --mpi=pmix --label \
    apptainer exec "$CONT" "$A/build/sdf2opmd" \
        -p "$DATA" -g "$PAT" -o "$OUT" --name 'simData_%04T.bp'

echo "done: $(find "$OUT" -maxdepth 1 -name '*.bp' | wc -l) iterations in $OUT"
