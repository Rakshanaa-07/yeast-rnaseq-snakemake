# Yeast RNA-seq analysis using Snakemake

CGSB assignment — Track A: differential gene expression in *Saccharomyces cerevisiae* following SNF2 deletion.

## Overview

This workflow compares six wild-type (WT) and six snf2 knockout samples using single-end 50 bp RNA-seq reads from ENA PRJEB5348 (Schurch/Gierliński yeast experiment). It uses fastp for read filtering, Salmon for transcript quantification, tximport and DESeq2 for gene-level differential expression, and MultiQC for consolidated quality control.

## Workflow

![Rule graph](figures/rulegraph.png)

The workflow trims reads, builds a transcriptome index, quantifies transcripts, maps transcript IDs to gene IDs, performs differential expression analysis and generates QC and statistical plots. See [full DAG](dag.pdf).

## Running on the cluster

The input data are provided on the teaching cluster. The original paths in `config.yaml` were unavailable on the login node used for this assignment, so `paths.yaml` supplies the accessible read-only paths without changing the default analysis parameters. On another system, adapt these paths to the local data locations.

```bash
conda create -n cgsb -c conda-forge -c bioconda 'snakemake>=8'
conda activate cgsb
conda install -c conda-forge graphviz pyyaml
snakemake -n --use-conda --configfile paths.yaml
sbatch run_snakemake.sbatch paths.yaml
```

The batch script requests eight CPU cores and 16 GB RAM. Run the parameter experiments separately, preserving the default outputs before rerunning:

```bash
cp -r results results_default
sbatch run_snakemake.sbatch experiment1.yaml
# Wait for completion before copying or submitting another run.
cp -r results results_experiment1
sbatch run_snakemake.sbatch experiment2.yaml
# Wait for completion.
cp -r results results_experiment2
```

The experiment YAML files include the path overrides and their respective DESeq2 settings. If the archived result directories already exist, use a fresh working copy to avoid overwriting or nesting them. Raw reads and large intermediate files are not required in the GitHub repository.

## Repository contents

| File or directory | Purpose |
|---|---|
| `Snakefile` | Workflow rules and dependencies |
| `config.yaml`, `paths.yaml`, `samples.tsv` | Defaults, cluster paths and sample metadata |
| `envs/`, `scripts/` | Conda environments and R analysis script |
| `run_snakemake.sbatch` | SLURM submission script |
| `experiment1.yaml`, `experiment2.yaml`, `my_params.yaml` | Parameter overrides |
| `results_default/`, `results_experiment1/`, `results_experiment2/` | Archived final outputs |
| `logs_default/`, `slurm-*.out` | Execution and QC logs |
| `dag.pdf`, `rulegraph.pdf` | Workflow graphs |
| `reproducibility_default.txt`, `reproducibility_probe.txt` | Dry-run evidence |
| `experiment_comparison.tsv` | Comparison of significant gene counts |
| `figures/` | PNG copies of original plots for GitHub display |
| `REPORT.md`, `AI_USE.md` | Interpretation and AI disclosure |

## Outputs

The DESeq2 table contains normalized mean expression, log2 fold change, standard error, test statistic, p-value, adjusted p-value and gene ID. Positive fold changes indicate higher expression in snf2 relative to WT. The volcano plot displays effect size and statistical evidence; PCA shows sample-level expression patterns. MultiQC summarizes read-processing and quantification QC.

See [REPORT.md](REPORT.md) for results and [AI_USE.md](AI_USE.md) for AI assistance disclosure.
