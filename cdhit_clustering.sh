#!/bin/bash
#SBATCH --job-name=osmodiamond_cdhit
#SBATCH --output=logs/cdhit_%j.out
#SBATCH --error=logs/cdhit_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=00:30:00

# ---------------------------------------------------------------------------
# osmodiamond — CD-HIT clustering
# Clusters osmo_refs_raw.faa at 90% amino acid identity to remove redundancy
# before building the DIAMOND database.
# ---------------------------------------------------------------------------

set -euo pipefail

SINGULARITY_IMAGE="/home/bverhaar/singularity_images/depot.galaxyproject.org-singularity-cd-hit%3A4.8.1--h5ca1c30_13.img"
INPUT="osmo_refs_raw.faa"
OUTPUT="osmo_refs_clustered.faa"
THREADS=8

mkdir -p logs

echo "Job ID        : ${SLURM_JOB_ID}"
echo "Date          : $(date)"
echo "Input         : ${INPUT}"
echo "Output        : ${OUTPUT}"
echo "Threads       : ${THREADS}"
echo ""

singularity exec --bind "${PWD}:${PWD}" --pwd "${PWD}" "${SINGULARITY_IMAGE}" \
    cd-hit \
        -i "${INPUT}" \
        -o "${OUTPUT}" \
        -c 0.90 \
        -n 5 \
        -T "${THREADS}" \
        -M 16000 \
        -d 0

echo ""
echo "Clustering complete: $(date)"
echo ""
echo "Per-family sequence counts after clustering:"
grep '>' "${OUTPUT}" \
    | cut -d'|' -f1 \
    | sed 's/>//' \
    | sort \
    | uniq -c \
    | sort -rn