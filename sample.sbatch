#!/bin/bash -le
#
#SBATCH --job-name=gatk4_variant_calling
#SBATCH --output=nextflow_%j.log
#SBATCH --time=02-00:00:00
#SBATCH --nodes=1
#SBATCH --tasks-per-node=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=6GB
#SBATCH --account=<your_slurm_account>   # Replace with your Slurm account (or remove line to use default)

module purge
module load nextflow/26.04.0

# --- User & Path Configuration ---
BASE_PATH="/scratch/${USER}/nextflow"
READS="/path/to/reads/*_R{1,2}.fastq.gz"
REF="/path/to/reference/genome.fa"
OUTDIR="${BASE_PATH}/results"

mkdir -p "${OUTDIR}" "${BASE_PATH}/tmp"

# --- Redirect All Nextflow & Apptainer State Out of /home ---
export NXF_HOME="${BASE_PATH}/.nextflow_home"
export NXF_CACHE_DIR="${BASE_PATH}/cache"
export NXF_WORK="${BASE_PATH}/work"
export NXF_TEMP="${BASE_PATH}/tmp"
export NXF_APPTAINER_CACHEDIR="/scratch/${USER}/apptainer_cache"
export NXF_SINGULARITY_CACHEDIR="/scratch/${USER}/apptainer_cache"
export APPTAINER_TMPDIR="${BASE_PATH}/tmp"
export SINGULARITY_TMPDIR="${BASE_PATH}/tmp"

export NXF_JVM_ARGS="-Xms512m -Xmx3g"

# Automatically pass the #SBATCH --account to Nextflow worker jobs if set
ACCOUNT_ARG=""
if [[ -n "${SLURM_JOB_ACCOUNT:-}" ]]; then
    ACCOUNT_ARG="--account ${SLURM_JOB_ACCOUNT}"
fi

# --- Run Pipeline ---
# Use -profile nyu on NYU Torch, or -profile slurm,apptainer on other Slurm clusters
nextflow run gencorefacility/variant-calling-pipeline-gatk4 \
    -r main \
    -profile nyu \
    ${ACCOUNT_ARG} \
    --reads "${READS}" \
    --ref "${REF}" \
    --outdir "${OUTDIR}" \
    -resume
