# Reprohackathon M2 BIBS-IA (2026) — Group 7

Reproducible RNA-Seq analysis pipelines developed for the **UE Reprohackathon**, using **Snakemake**, **Apptainer/Singularity**, and **Git**.

## Group members

* **Inés MALFAIT**
* **Stefan KASSEM**
* **Andrés GARCÍA MORENO**
* **Mathis DA SILVA CARVALHO**

## Sub-projects

* **[Project 1 (`article1/`)](article1/README.md):** Reproduction of Peyrusson *et al.* (*Nature Communications*, 2020) — transcriptional profiling of intracellular *Staphylococcus aureus* persister cells exposed to oxacillin (SRA: `SRP227811` / GEO: `GSE139659`), reproducing differential expression results, Fig. 3c, and Supplementary Fig. 3.
* **[Project 2 (`project2_toxoplasma/`)](project2_toxoplasma/README.md):** Reproduction of Hu *et al.* (*Frontiers in Microbiology*, 2020) — host brain transcriptomic profiling in mice infected with *Toxoplasma gondii* oocysts at acute (day 11) and chronic (day 33) stages (SRA: `PRJNA483261`).

## Prerequisites

* **Snakemake** (`>= 7.0`, tested with `9.27.2`)
* **Apptainer / Singularity** (`>= 1.1`, tested with Apptainer `1.5.5`, invoked via `--use-apptainer`)
* **wget**, **gzip**, and standard shell utilities

### Installing prerequisites on a fresh Ubuntu VM (if not pre-installed)

1. **Install Apptainer and pipx:**
   ```bash
   sudo add-apt-repository -y ppa:apptainer/ppa
   sudo apt update
   sudo apt install -y apptainer pipx wget gzip
   pipx ensurepath
   source ~/.bashrc
   apptainer --version
   ```

2. **Install Snakemake:**
   ```bash
   pipx install snakemake
   snakemake --version
   ```

## Quick start

To run **Project 1**:
```bash
cd article1
chmod +x run.sh
./run.sh
```

To run **project2_toxoplasma**:

**Important — Snakemake/PuLP compatibility:** When installing Snakemake with `pipx`, inject `pulp<2.8` into the Snakemake environment to avoid dependency compatibility issues:

```bash
pipx install snakemake
pipx inject snakemake "pulp<2.8"
```

This compatibility requirement was identified during the setup of the project environment.

```bash
cd project2_toxoplasma
chmod +x run.sh
./run.sh
```
