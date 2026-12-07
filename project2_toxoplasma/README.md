# Project 2 — Reproducible RNA-seq Analysis of *Toxoplasma gondii* Infection

## Overview

This project aims to reproduce the transcriptomic analysis presented in:

**Hu et al. (2020).** *Frontiers in Microbiology.*

The study investigates the host brain transcriptomic response to *Toxoplasma gondii* infection in mice, comparing acute and chronic stages of infection.

The reproduction focuses on **Figure 2B**, which presents a four-set Venn diagram showing the overlap between differentially expressed transcripts (DETs) at two infection stages:

- Acute infection: day 11 post-infection.
- Chronic infection: day 33 post-infection.

For each stage, upregulated and downregulated transcripts are considered separately.

The workflow is implemented using **Snakemake**, with software dependencies managed through **Apptainer/Singularity containers**, to improve reproducibility and portability.

## Study data

The RNA-seq data are available through the NCBI Sequence Read Archive (SRA).

| Information | Description |
|---|---|
| BioProject | `PRJNA483261` |
| Organism | *Mus musculus* |
| Infection model | *Toxoplasma gondii* oocyst infection |
| Acute stage | Day 11 |
| Chronic stage | Day 33 |
| Sequencing | Paired-end RNA-seq |
| Number of samples | 12 |
| Replicates | 3 per experimental group |
| Reference genome | Mouse GRCm38.p6 |
| Annotation | Ensembl Release 100 |

The sample-to-run correspondence and experimental metadata are provided in `config/samples.tsv`.

## Workflow

The complete analysis is automated using Snakemake and organized into the following steps:

1. **Data acquisition**
   - Download sequencing data from NCBI SRA.
   - Retrieve the reference genome and gene/transcript annotation.

2. **Read preprocessing**
   - Perform quality trimming using Trimmomatic.
   - Remove adapters and low-quality read sequences.

3. **Transcript quantification**
   - Build the Salmon reference index.
   - Quantify transcript abundance for each sample.

4. **Differential expression analysis**
   - Import transcript-level quantification results using `tximport`.
   - Perform differential expression analysis with DESeq2.
   - Compare infected and control samples at day 11 and day 33.

5. **Differentially expressed transcript selection**
   - Identify upregulated and downregulated transcripts.
   - Apply the selected statistical and fold-change thresholds.

6. **Venn diagram generation**
   - Compare the four transcript sets:
     - Acute upregulated
     - Acute downregulated
     - Chronic upregulated
     - Chronic downregulated
   - Generate a four-set Venn diagram to reproduce Figure 2B.

## Software and dependencies

### System requirements

- Linux (Ubuntu recommended)
- Snakemake **7.32.4**
- Apptainer / Singularity (tested with Apptainer 1.5.5)
- `wget`, `gzip` and standard shell utilities

**Important — Snakemake version:** This project specifically uses Snakemake 7.32.4. Its workflow relies on the legacy `--use-singularity` option for container execution. Newer Snakemake versions use a different container execution interface and may require workflow modifications.

### Installing prerequisites

Install Apptainer and the required utilities if they are not already available:

```bash
sudo add-apt-repository -y ppa:apptainer/ppa
sudo apt update
sudo apt install -y apptainer wget gzip
```

Install the compatible Snakemake version:

```bash
pip install "snakemake"
pipx inject snakemake "pulp<2.8"
```

Check the installation:

```bash
snakemake --version
apptainer --version
```

### Containerized software

The workflow uses containers to manage the bioinformatics tools and their dependencies.

| Tool | Version | Purpose |
|---|---:|---|
| SRA Toolkit (`fasterq-dump`) | 3.1.0 | SRA data download |
| Trimmomatic | 0.39 | Read quality trimming |
| Salmon | 1.2.0 | Transcript quantification |
| R / DESeq2 | DESeq2 1.40.2 | Differential expression analysis |
| VennDiagram | R package | Venn diagram visualization |

The DESeq2 container is based on `getwilds/deseq2:1.40.2`.

Container images are managed through the scripts in `containers/`. They do not need to be committed to the Git repository.

## Repository structure

```text
article2/
├── Snakefile
├── README.md
├── config/
│   └── samples.tsv
├── containers/
│   ├── adapters/
│   │   └── TruSeq3-PE.fa
│   ├── install_containers.sh
│   └── install_deseq2.sh
├── data/
│   ├── raw/
│   │   └── fastq/
│   ├── reference/
│   └── processed/
├── docs/
│   └── SraRunInfo.csv
├── logs/
├── results/
│   ├── quantification/
│   └── trimmed/
├── scripts/
│   ├── deseq2.R
│   ├── test_hypotheses.R
│   └── venn.R
└── workflow/
    └── rules/
        ├── genome.smk
        ├── reads.smk
        ├── trimming.smk
        ├── salmon.smk
        ├── deseq2.smk
        └── venn.smk
```

## Configuration

The experimental design is defined in:

```text
config/samples.tsv
```

This file associates each biological sample with its SRA run accession, infection condition and time point.

The workflow uses this configuration to organize the samples and perform the appropriate comparisons.

## Running the workflow

Clone the repository:

```bash
git clone https://github.com/inesmalfait/repro-projet-groupe7.git
cd repro-projet-groupe7/project2_toxoplasma
```

Make the execution script executable:

```bash
chmod +x run.sh
```

Run the complete workflow:

```bash
./run.sh
```

The workflow automatically executes the required steps according to the dependencies defined in the Snakemake rules.

**Note:** Run the workflow with the compatible Snakemake 7.32.4 installation and Apptainer available on the system.

## Differential expression analysis

Differential expression is assessed independently at the acute and chronic stages, comparing infected and control samples.

The analysis is performed at the transcript level using `tximport` and DESeq2.

The final transcript selection uses the following criteria:

- Adjusted p-value (`padj`) < 0.05.
- Absolute log2 fold change ≥ 1.5.
- Minimum expression filtering as implemented in the DESeq2 analysis script.

Transcripts are separated into upregulated and downregulated sets according to the sign of their log2 fold change.

The script `test_hypotheses.R` also explores alternative analysis choices, including transcript-level versus gene-level analysis and different statistical and fold-change thresholds.

## Results

The main objective is to reproduce the four-set Venn diagram presented in Figure 2B of Hu et al. (2020).

The resulting diagram compares:

1. Acute upregulated transcripts.
2. Acute downregulated transcripts.
3. Chronic upregulated transcripts.
4. Chronic downregulated transcripts.

The generated results and intermediate files are stored under `results/`.

The Venn diagram is generated by:

```text
scripts/venn.R
```

The differential expression analysis is performed by:

```text
scripts/deseq2.R
```

## Reproducibility considerations

Several methodological details can influence the reproduction of the published results:

- Reference genome and annotation versions.
- Read trimming and quality-filtering parameters.
- Transcript quantification settings.
- Transcript-level versus gene-level analysis.
- Statistical significance criteria.
- Low-expression filtering.
- Construction of the transcript sets used for the Venn diagram.

The original article does not provide every implementation detail required to reconstruct the complete computational workflow exactly. These limitations are considered when interpreting differences between the reproduced and published results.

## References

Hu et al. (2020). *Frontiers in Microbiology.*

NCBI Sequence Read Archive — BioProject `PRJNA483261`.

Ensembl reference genome and annotation — *Mus musculus*, GRCm38.p6, Release 100.
