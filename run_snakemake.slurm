#!/bin/bash
#SBATCH --job-name=dsa_catalog_lift
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#SBATCH --time=2-00:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --partition=medium
# Partition of this controller job only: one that allows the --time above; change it for your cluster. The pipeline
# steps' partitions are set in configs/resources.yaml.

# Snakemake controller job: submits every pipeline step as its own Slurm job and waits for them.
#
# Usage, from the pipeline directory (the log paths above are relative to it):
#   sbatch run_snakemake.slurm configs/<run>.yaml [max concurrent jobs, default 10]
#
# Environment variables (optional):
#   CONDA_ENV      conda environment to activate [dsa-catalog-lift, from environment.yml]
#   SLURM_ACCOUNT  Slurm account to charge the pipeline jobs to (omitted if unset)
#
# Resubmitting with the same config resumes the run: the work folder (work_dirs/<run_name>) is fixed per run, so
# completed steps are kept and partly written outputs are redone (--rerun-incomplete). Running jobs are lost if the
# controller is cancelled, so keep --time above the expected run time (about 1-2 h per DSA when jobs run in parallel).

set -eo pipefail

config=$(realpath "${1:?usage: sbatch run_snakemake.slurm configs/<run>.yaml [jobs]}")
jobs=${2:-10}
pipeline_dir=${SLURM_SUBMIT_DIR:-$(pwd)}
resources=${pipeline_dir}/configs/resources.yaml
snakefile=${pipeline_dir}/snakemake/Snakefile
[[ -f ${snakefile} ]] || { echo "Submit from the pipeline directory (no ${snakefile})" >&2; exit 1; }

# Activate the environment (conda must be available, e.g. through your cluster's module system). If conda is not
# available, the environment's tools must already be on PATH.
if command -v conda >/dev/null; then
    eval "$(conda shell.bash hook)"
    conda activate "${CONDA_ENV:-dsa-catalog-lift}"
fi
# Stop before submitting anything if a required tool is missing (the pipeline jobs inherit this environment)
for tool in snakemake minimap2 samtools python; do
    if ! command -v "${tool}" >/dev/null; then
        echo "Error: ${tool} not found. Activate the conda environment from environment.yml (make conda available," \
             "and set CONDA_ENV if the environment has another name), or put its tools on PATH." >&2
        exit 1
    fi
done
echo "Using snakemake $(snakemake --version), $(minimap2 --version 2>&1 | head -1) (minimap2), $(samtools --version | head -1)" >&2

# The work folder is named after run_name in the config
run_name=$(python -c 'import sys, yaml; print(yaml.safe_load(open(sys.argv[1])).get("run_name", "dsa_lift"))' "${config}")
work_dir=${pipeline_dir}/work_dirs/${run_name}
mkdir -p "${work_dir}"

# Every pipeline step's partition comes from configs/resources.yaml; only the Slurm account is set here, if given
account=()
[[ -n ${SLURM_ACCOUNT:-} ]] && account=(--default-resources "slurm_account=${SLURM_ACCOUNT}")

snakemake --snakefile "${snakefile}" --configfile "${config}" "${resources}" --directory "${work_dir}" --unlock

snakemake \
    --snakefile "${snakefile}" \
    --configfile "${config}" "${resources}" \
    --executor slurm "${account[@]}" \
    --slurm-keep-successful-logs \
    --directory "${work_dir}" \
    --jobs "${jobs}" \
    --restart-times 2 \
    --latency-wait 60 \
    --rerun-incomplete
