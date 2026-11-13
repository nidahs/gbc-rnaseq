#!/bin/bash
#SBATCH -p shared
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH -t 48:00:00
#SBATCH -J nf_rnaseq
#SBATCH -A gtw111
#SBATCH --constraint=lustre
#SBATCH -o logs/nf_rnaseq.%j.out
#SBATCH -e logs/nf_rnaseq.%j.err
#SBATCH --export=ALL
#
# Usage: sbatch scripts/run_rnaseq.sh <params.yaml> [profile]

set -eo pipefail

PARAMS_FILE=${1:?Give a params file, e.g. params/test.yaml}
PROFILE=${2:-singularity}
PIPELINE_VERSION=3.22.1

module purge
module load cpu slurm singularitypro/4.1.2 anaconda3/2021.05/q4munrg

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate /expanse/lustre/projects/gtw111/$USER/envs/nextflow_env

export PATH="$HOME/bin:$PATH"
export NXF_HOME="$HOME/.nextflow"
export NXF_WORK=/expanse/lustre/projects/gtw111/$USER/nf_work
export NXF_SINGULARITY_CACHEDIR=/expanse/lustre/projects/gtw111/$USER/nf_singularity_cache
export NXF_OPTS='-Xms1g -Xmx4g'

nextflow run nf-core/rnaseq \
    -r "$PIPELINE_VERSION" \
    -profile "$PROFILE" \
    -c conf/expanse.config \
    -params-file "$PARAMS_FILE" \
    -work-dir "$NXF_WORK/rnaseq" \
    -resume
