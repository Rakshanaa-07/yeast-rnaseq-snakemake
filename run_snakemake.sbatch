#!/bin/bash
# =============================================================================
# Runs the whole pipeline inside ONE SLURM job with 8 cores.
#
# Submit from the LOGIN node, inside this folder:
#   sbatch run_snakemake.sbatch                    # default parameters
#   sbatch run_snakemake.sbatch my_params.yaml     # defaults + your changes
#
# Then:
#   squeue -u $USER             # is the job waiting (PD) or running (R)?
#   tail -f slurm-<jobid>.out   # follow Snakemake's progress (Ctrl-C stops watching, not the job)
#   scancel <jobid>             # stop the job
#
# If a step fails: read slurm-<jobid>.out and that step's file in logs/,
# fix the problem, and submit again. Finished steps are not repeated.
# =============================================================================

# name shown by squeue
#SBATCH --job-name=cgsb_smk
# partition (queue) to run on
#SBATCH --partition=cpu_student
# cores for this job (the per-user maximum)
#SBATCH --cpus-per-task=8
# memory for this job
#SBATCH --mem=16G
# maximum run time (hh:mm:ss); the job is stopped after this
#SBATCH --time=08:00:00
# log file; %j becomes the job ID
#SBATCH --output=slurm-%j.out

# Stop at the first error, and treat unset variables as errors.
set -euo pipefail

# Make "conda activate" work inside a batch job, then load the environment
# that contains Snakemake (created once, see the assignment sheet).
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate cgsb

# --cores: use the cores SLURM gave this job (8)
# --use-conda: build/use the software environment in envs/ for each rule
# --rerun-incomplete: redo any step that was interrupted half-way
# If you give a file (my_params.yaml), it is added on top of config.yaml.
snakemake --cores "$SLURM_CPUS_PER_TASK" --use-conda --rerun-incomplete \
  ${1:+--configfile config.yaml "$1"}
