# Project 1: *Staphylococcus aureus* Persister Cells RNA-Seq

Reproducible Snakemake workflow reproducing the differential gene expression analysis, **Figure 3c**, and **Supplementary Figure 3** from:

> Peyrusson, F. *et al.* Intracellular *Staphylococcus aureus* persisters upon antibiotic exposure. *Nat. Commun.* **11**, 2200 (2020). https://www.nature.com/articles/s41467-020-15966-7

---

## Directory contents

```text
article1/
├── Snakefile                       # Snakemake workflow
├── run.sh                          
├── README.md                       
├── GSE139659_IPvsctrl.complete.xls # Authors' published DESeq2 table (reference benchmark)
├── recipes/                        # Custom Apptainer/Singularity recipes & local build script
│   ├── Singularity.bowtie_0.12.7
│   ├── Singularity.cutadapt_1.11
│   ├── Singularity.deseq2_1.16
│   ├── Singularity.subread_1.4.6-p3
│   └── build_containers.sh         # Fallback script to build custom .img files locally
└── scripts/
    └── deseq2_analysis.R           # DESeq2 modeling, annotation mapping, and ggplot2 MA-plots
```

---

## Experimental design and data sources

* **Sequencing Reads (SRA `SRP227811` / GEO `GSE139659`):** 6 single-end RNA-Seq libraries downloaded automatically via `fasterq-dump`:
  * **Intracellular persisters (`persister`, $n = 3$):** `SRR10379721`, `SRR10379722`, `SRR10379723`
  * **Exponential control (`control`, $n = 3$):** `SRR10379724`, `SRR10379725`, `SRR10379726`
* **Reference Genome & Annotations:**
  * *Staphylococcus aureus* subsp. *aureus* NCTC 8325 chromosome (`CP000253.1`, FASTA and GFF3 via NCBI)
  * **KEGG BRITE (`br:sao00001`):** Identifies translation pathway genes and aminoacyl-tRNA synthetases for Fig. 3c
  * **UniProt Proteome (`UP000008816`):** Maps ordered locus tags (`SAOUHSC_*`) to primary gene symbols (including `pth` / `SAOUHSC_00487`)

---

## Software and containerization

Every processing step runs inside a version-pinned Apptainer/Singularity container hosted on Zenodo:

* **Custom-built containers (`recipes/` $\rightarrow$ Zenodo record `24558817`):** Written from scratch for tools whose exact versions were specified in the paper (`cutadapt` v1.11, `bowtie` v0.12.7, `subread` v1.4.6-p3, and `R` v3.4.1 / `DESeq2` v1.16) and were not available in those exact versions on Damona. A helper script (`recipes/build_containers.sh`) is also provided in case Zenodo downloads are unavailable or you prefer to build the `.img` files locally from the `Singularity.*` recipes.
* **Pre-existing Damona containers (Zenodo):** Reused directly from the Damona registry for `sratoolkit` (v3.1.0) and `samtools` (v1.17)—choosing the latest available releases in Damona because no software versions were specified in the article for SRA retrieval or BAM sorting/indexing.

| Workflow Step | Tool & Version | Source | Container Image (Zenodo) |
| :--- | :--- | :--- | :--- |
| SRA download | `sratoolkit` v3.1.0 | Damona registry (latest available) | `zenodo.org/record/10894351/.../sratoolkit_3.1.0.img` |
| Adapter & quality trimming | `cutadapt` v1.11 | Custom recipe (`recipes/`) | `zenodo.org/records/24558817/.../cutadapt_1.11.img` |
| Genome indexing & alignment | `bowtie` v0.12.7 | Custom recipe (`recipes/`) | `zenodo.org/records/24558817/.../bowtie_0.12.7.img` |
| BAM sorting & indexing | `samtools` v1.17 | Damona registry (latest available) | `zenodo.org/record/7987999/.../samtools_1.17_minimap2_2.24.0.img` |
| Gene-level read counting | `subread` (`featureCounts`) v1.4.6-p3 | Custom recipe (`recipes/`) | `zenodo.org/records/24558817/.../subread_1.4.6-p3.img` |
| Differential expression & plots | `R` v3.4.1 / `DESeq2` v1.16 | Custom recipe (`recipes/`) | `zenodo.org/records/24558817/.../deseq2_1.16.img` |

---

## How to reproduce

1. **Navigate to `article1/` and launch `run.sh`:**
   ```bash
   cd article1
   chmod +x run.sh
   ./run.sh
   ```
   *(Optionally pass a custom core count, e.g. `./run.sh 8`, or any extra Snakemake flags.)*

2. **Build custom containers locally (optional fallback):**
   If downloading the pre-built images from Zenodo fails—or if you want to rebuild the custom images directly from the `Singularity.*` recipes—run:
   ```bash
   cd recipes
   chmod +x build_containers.sh
   ./build_containers.sh
   ```
   *(You can then point the `container:` paths in `Snakefile` to the locally built `.img` files.)*

3. **Dry-run the workflow DAG (optional):**
   ```bash
   snakemake -n -p --use-apptainer
   ```

4. **Force complete re-execution from scratch (optional):**
   ```bash
   snakemake --cores 4 --use-apptainer --forceall
   ```

---

## Key outputs

All generated outputs are written under `article1/results/`:

* `results/deseq2/deseq2_results.csv` — Full DESeq2 table (`2,967` genes tested; `1,483` DEGs at `padj < 0.05`: `711` up-regulated and `772` down-regulated in persisters, closely matching the `1,477` DEGs reported by Peyrusson *et al.*).
* `results/plots/fig3c_ma_translation.pdf` — Reproduction of **Fig. 3c** (MA-plot of translation-related genes, highlighting `frr`, `infA`, `infB`, `infC`, `tsf`, `pth`, and aminoacyl-tRNA synthetases).
* `results/plots/supp_fig3_ma_all.pdf` — Reproduction of **Supplementary Fig. 3** across all `2,967` genes using unshrunken MLE $\log_2\text{FC}$ values (`DESeq2` 1.16 default `betaPrior = FALSE`).
* `results/plots/supp_fig3_ma_all_shrunk.pdf` — Reproduction of **Supplementary Fig. 3** using normal-prior $\log_2\text{FC}$ shrinkage (`lfcShrink()`), matching the Sequana `plotMA` profile in the published figure while keeping the exact same `padj < 0.05` DEG call set.