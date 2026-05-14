#!/bin/bash
#SBATCH --job-name=osmodiamond_makedb
#SBATCH --output=logs/makedb_%j.out
#SBATCH --error=logs/makedb_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=00:30:00

# ---------------------------------------------------------------------------
# osmodiamond — DIAMOND database build
# Builds a DIAMOND protein database from the CD-HIT clustered reference FASTA.
# ---------------------------------------------------------------------------

set -euo pipefail

SINGULARITY_IMAGE="/home/bverhaar/singularity_images/depot.galaxyproject.org-singularity-diamond-2.1.12--hdb4b4cc_1.img"
INPUT="osmo_refs_clustered.faa"
DB="osmodiamond"
THREADS=${SLURM_CPUS_PER_TASK}

mkdir -p logs

echo "Job ID        : ${SLURM_JOB_ID}"
echo "Date          : $(date)"
echo "Input         : ${INPUT}"
echo "Database      : ${DB}.dmnd"
echo "Threads       : ${THREADS}"
echo ""

singularity exec \
    --bind "${PWD}" \
    "${SINGULARITY_IMAGE}" \
    diamond makedb \
        --in "${PWD}/${INPUT}" \
        --db "${PWD}/${DB}" \
        --threads "${THREADS}"

echo ""
echo "Database build complete: $(date)"
echo "Output: ${DB}.dmnd"