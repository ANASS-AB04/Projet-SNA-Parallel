#!/usr/bin/env bash
# =============================================================================
#  job_plafrim.sh — Job SLURM pour PlaFRIM.
#  Soumission : sbatch scripts/job_plafrim.sh        Suivi : squeue -u $USER
# =============================================================================
#SBATCH --job-name=chaleur_schwarz
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --time=00:30:00
#SBATCH --output=slurm-%j.out
##SBATCH --constraint=bora
##SBATCH --exclusive             # nœud entier : mesures de temps plus fiables

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"

