#!/usr/bin/env bash
#SBATCH --job-name=peptide-sims
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=04:00:00
#SBATCH --output=slurm-%j.out
#SBATCH --error=slurm-%j.err
set -euo pipefail

# Activate your environment / load your site's GROMACS and AmberTools modules
# before submitting. Edit partition, memory and walltime for your cluster.
# Run from the repository root: sbatch templates/slurm.sh configs/amber_ff19sb.toml
# This script does NOT submit itself or launch an MPI process group.
config=${1:?Supply a configuration path relative to the submission directory}
cd "${SLURM_SUBMIT_DIR:?Submit this script using sbatch}"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
python -m peptide_sim.cli run "$config" "${@:2}"
