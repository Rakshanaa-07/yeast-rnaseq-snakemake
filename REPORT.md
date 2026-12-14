# RNA-seq analysis report — Track A

## 1. Reproducibility probe (Task 5)

After the default run, the dry run with `paths.yaml` reported that all requested files were present and up to date. The adjusted p-value cutoff was then changed from 0.05 to 0.01 in `my_params.yaml`.

```bash
snakemake -n --use-conda --configfile paths.yaml my_params.yaml
```

| Rule | Jobs scheduled |
|---|---:|
| deseq2 | 1 |
| all | 1 |
| Total | 2 |

Only DESeq2 needs to recompute its outputs because the changed parameter belongs to that rule. The `all` target depends on those outputs; it does not perform biological analysis itself. Read trimming, indexing, transcript quantification, transcript-to-gene mapping and MultiQC do not need to rerun. This demonstrates parameter-aware incremental execution. The dry-run logs contain Conda plugin warnings, but the job summary was produced successfully.

Evidence: [default dry run](reproducibility_default.txt), [parameter probe](reproducibility_probe.txt).

## 2. Default result and sanity checks (Task 6)

The workflow completed all 29 jobs in SLURM job 46950. Of 6,571 genes, 2,253 had adjusted p-values below 0.05 (1,027 upregulated and 1,226 downregulated in snf2 relative to WT). This indicates widespread expression changes following deletion of SNF2, a chromatin-remodelling factor. Differential expression alone does not establish direct regulation by SNF2.

The deleted gene, SNF2 (YOR290C), had log2 fold change −10.14 and adjusted p-value 1.53 × 10⁻³¹, supporting the expected knockout and sample-label orientation.

Across all 12 samples, fastp retained 99.57% of reads (per-sample range 99.52–99.61%). Salmon mapped 83.06% of retained fragments overall (78.51–85.79% per sample). These are pooled proportions calculated from the archived logs. Salmon reported potential strand bias in at least WT_1; this is a QC caveat rather than proof of incorrect library orientation. See the [MultiQC report](results_default/multiqc/multiqc_report.html).

PC1 explains 72% of variance and separates WT from snf2, while PC2 explains 11%. WT replicates show greater spread along PC2, including two visibly separated subgroups, whereas snf2 replicates are more compact. No point crosses into the opposite condition cluster. The PCA is not labelled by individual sample, so the identity and cause of the WT subgroup differences cannot be established from the plot alone.

| Default PCA | Default volcano |
|---|---|
| ![Default PCA](figures/default_pca.png) | ![Default volcano](figures/default_volcano.png) |

## 3. Parameter experiments

Each experiment differs from the default in one analysis parameter; preprocessing and quantification settings remain unchanged.

| Setting / result | Default | Experiment 1 | Experiment 2 |
|---|---:|---:|---:|
| Adjusted p-value cutoff | 0.05 | 0.01 | 0.05 |
| Log2 fold-change threshold | 0 | 0 | 1 |
| Total genes | 6571 | 6571 | 6571 |
| Significant genes | 2253 | 1648 | 136 |
| Upregulated | 1027 | 672 | 30 |
| Downregulated | 1226 | 976 | 106 |

### Experiment 1: stricter adjusted p-value cutoff

Changing the cutoff from 0.05 to 0.01 reduced significant calls by 605 (26.9%). A stricter false discovery rate criterion requires stronger statistical evidence. DESeq2 also uses alpha for independent filtering, so adjusted p-values need not be identical between runs. PCA remained unchanged because the expression data and transformation were unchanged.

| Experiment 1 PCA | Experiment 1 volcano |
|---|---|
| ![Experiment 1 PCA](figures/experiment1_pca.png) | ![Experiment 1 volcano](figures/experiment1_volcano.png) |

### Experiment 2: minimum effect size

Changing `lfc_threshold` from 0 to 1, with the adjusted p-value cutoff restored to 0.05, reduced significant calls by 2,117 (94.0%) compared with the default. DESeq2 now tests whether the absolute log2 fold change exceeds 1 (a greater than twofold expression difference), rather than simply testing against zero. This is a different statistical hypothesis, not just a post-hoc filter on fold changes. The PCA remained unchanged.

| Experiment 2 PCA | Experiment 2 volcano |
|---|---|
| ![Experiment 2 PCA](figures/experiment2_pca.png) | ![Experiment 2 volcano](figures/experiment2_volcano.png) |

## 4. Conclusions

The separation of WT and snf2 samples and strong downregulation of SNF2 were consistent across all runs. The number of significant genes was highly sensitive to statistical settings, particularly the effect-size threshold. Downregulated genes outnumbered upregulated genes in all three runs. These observations support a broad transcriptional response to SNF2 deletion, while the exact number of genes called differentially expressed depends on the chosen criteria.

Supporting files: [comparison table](experiment_comparison.tsv), [experiment 1 settings](experiment1.yaml), [experiment 2 settings](experiment2.yaml), [default DE table](results_default/deseq2/de_results.tsv), [experiment 1 DE table](results_experiment1/deseq2/de_results.tsv), [experiment 2 DE table](results_experiment2/deseq2/de_results.tsv).
