# =============================================================================
# CGSB Assignment- Track A: RNA-seq differential expression in yeast
#   Question: which genes change expression when SNF2 is deleted (WT vs snf2)?
#
# How to run (from this folder; see run_snakemake.sbatch):
#   snakemake -n                                    # dry run: list jobs, run nothing
#   sbatch run_snakemake.sbatch                     # full run with default parameters
#   sbatch run_snakemake.sbatch my_params.yaml      # defaults + your changes
#
# How Snakemake reads this file:
#   - Each `rule` is one step: it turns `input` files into `output` files.
#   - Snakemake starts from the files listed in `rule all` and works backwards,
#     finding the rule that makes each missing file, until it reaches the raw data.
#   - `{sample}` is a wildcard: one rule, run once per sample.
# =============================================================================

import pandas as pd

# ---- Settings ---------------------------------------------------------------
# All paths and default parameters live in config.yaml; nothing is hard-coded here.
# Values in my_params.yaml (if given on the command line) override these defaults.
configfile: "config.yaml"

# The sample sheet: one row per sample, with columns sample, condition, fastq.
samples = pd.read_csv(config["samples"], sep="\t").set_index("sample", drop=False)
SAMPLES = samples.index.tolist()               # e.g. ["WT_1", ..., "snf2_7"]
READS = config["reads_dir"].rstrip("/")        # folder holding the raw FASTQ files


# ---- Target: the final files we want ----------------------------------------
# Snakemake builds whatever is needed to create these files.
rule all:
    input:
        "results/deseq2/de_results.tsv",       # table of all genes, with fold change and padj
        "results/deseq2/volcano.pdf",          # volcano plot
        "results/deseq2/pca.pdf",              # sample PCA
        # TODO (Task 2): write a MultiQC rule at the end of this file, then
        # remove the # from the next line so Snakemake builds the report.
        "results/multiqc/multiqc_report.html",


# ---- Step 1: read trimming and QC with fastp (one job per sample) -----------
# TODO [BLANK-1] Write `rule fastp`. Skill: a per-sample rule with a wildcard
#   and parameters taken from the config.
#   input : the raw FASTQ for {sample}. Its file name is in samples.tsv; join it
#           to READS. Hint: an input function, e.g. `lambda wc: ...` (wc.sample
#           holds the sample name).
#   output: results/trimmed/{sample}.fastq.gz      (trimmed reads)
#           results/trimmed/{sample}.fastp.json    (QC report, for MultiQC)
#           results/trimmed/{sample}.fastp.html    (QC report, for you)
#   params: qualified_quality and length_required from config["fastp"]
#   threads: 2 | log: logs/fastp/{sample}.log | conda: envs/qc.yaml
#   shell : fastp with options -i -o -q -l -j -h -w  (run `fastp --help` to see what each does)


# ---- Step 2: build the Salmon index (runs once) -----------------------------
# Salmon cuts every transcript into k-mers (words of length k) and stores them,
# so reads can later be matched to transcripts quickly.
rule salmon_index:
    input: config["transcriptome"]
    output: directory("results/salmon_index")   # output is a whole folder
    params: k=config["salmon"]["kmer"]          # k-mer length; must be odd and <= 31
    threads: 4
    log: "logs/salmon_index.log"
    conda: "envs/salmon.yaml"
    shell: "salmon index -t {input} -i {output} -k {params.k} -p {threads} &> {log}"


# ---- Step 3: quantify each sample with Salmon (one job per sample) ----------
# TODO [BLANK-2] Write `rule salmon_quant`. Skill: a rule with several inputs,
#   one of which is a folder made by another rule.
#   input : the trimmed FASTQ for {sample} AND the Salmon index folder
#   output: results/salmon/{sample}/quant.sf
#   threads: 4 | log: logs/salmon/{sample}.log | conda: envs/salmon.yaml
#   shell : salmon quant, with: the index (-i), automatic library type (-l A),
#           single-end reads (-r), threads (-p), --validateMappings,
#           output folder results/salmon/{sample} (-o)


# ---- Step 4: map transcripts to genes (runs once) ---------------------------
# Each FASTA header contains the transcript ID and "gene:<gene ID>".
# This writes a two-column table: transcript ID <tab> gene ID.
rule tx2gene:
    input: config["transcriptome"]
    output: "results/tx2gene.tsv"
    shell:
        r"""zcat {input} | grep '^>' | sed -E 's/^>(\S+).*gene:(\S+).*/\1\t\2/' > {output}"""


# ---- Step 5: differential expression with DESeq2 (one job, all samples) -----
# TODO [BLANK-3] Write `rule deseq2`. Skill: an aggregating rule (needs ALL
#   samples) that calls an R script.
#   input : quant.sf of every sample (hint: expand), results/tx2gene.tsv,
#           and the sample sheet
#   output: results/deseq2/de_results.tsv, volcano.pdf, pca.pdf
#   params: padj and lfc_threshold from config["deseq2"]
#   log: logs/deseq2.log | conda: envs/deseq2.yaml
#   script: scripts/deseq2.R
#   Read the script first: it uses names like snakemake@input[["quants"]].
#   Your input, output and params must use exactly those names.

# ---- QC summary: MultiQC (Task 2) -------------------------------------------
# TODO (Task 2) Write `rule multiqc`: collect all fastp reports (.fastp.json)
#   and Salmon outputs into results/multiqc/multiqc_report.html.
#   log: logs/multiqc.log | conda: envs/qc.yaml (MultiQC is already in it)
#   Think about the input: what must exist before MultiQC runs?
rule fastp:
    input:
        lambda wc: READS + "/" + samples.loc[wc.sample, "fastq"]
    output:
        reads="results/trimmed/{sample}.fastq.gz",
        json="results/trimmed/{sample}.fastp.json",
        html="results/trimmed/{sample}.fastp.html"
    params:
        q=config["fastp"]["qualified_quality"],
        l=config["fastp"]["length_required"]
    threads: 2
    log: "logs/fastp/{sample}.log"
    conda: "envs/qc.yaml"
    shell:
        "fastp -i {input} -o {output.reads} "
        "-q {params.q} -l {params.l} "
        "-j {output.json} -h {output.html} "
        "-w {threads} > {log} 2>&1"

rule salmon_quant:
    input:
        reads="results/trimmed/{sample}.fastq.gz",
        index="results/salmon_index"
    output:
        "results/salmon/{sample}/quant.sf"
    threads: 4
    log: "logs/salmon/{sample}.log"
    conda: "envs/salmon.yaml"
    shell:
        "salmon quant -i {input.index} -l A "
        "-r {input.reads} -p {threads} "
        "--validateMappings "
        "-o results/salmon/{wildcards.sample} "
        "> {log} 2>&1"



rule deseq2:
    input:
        quants=expand("results/salmon/{sample}/quant.sf", sample=SAMPLES),
        tx2gene="results/tx2gene.tsv",
        samples=config["samples"]
    output:
        res="results/deseq2/de_results.tsv",
        volcano="results/deseq2/volcano.pdf",
        pca="results/deseq2/pca.pdf"
    params:
        padj=config["deseq2"]["padj"],
        lfc=config["deseq2"]["lfc_threshold"]
    log: "logs/deseq2.log"
    conda: "envs/deseq2.yaml"
    script: "scripts/deseq2.R"

rule multiqc:
    input:
        fastp=expand("results/trimmed/{sample}.fastp.json", sample=SAMPLES),
        salmon=expand("results/salmon/{sample}/quant.sf", sample=SAMPLES)
    output:
        "results/multiqc/multiqc_report.html"
    log: "logs/multiqc.log"
    conda: "envs/qc.yaml"
    shell:
        "multiqc results/trimmed results/salmon "
        "-o results/multiqc -f > {log} 2>&1"

