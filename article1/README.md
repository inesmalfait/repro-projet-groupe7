# Project 1: *Staphylococcus aureus* Persister Cells RNA-Seq

Reproducible Snakemake workflow reproducing the differential gene expression analysis, Figure 3c, and Supplementary Figure 3 from:

Peyrusson, F. *et al.* Intracellular *Staphylococcus aureus* persisters upon antibiotic exposure. *Nat. Commun.* **11**, 2200 (2020). https://www.nature.com/articles/s41467-020-15966-7

---

## Directory contents

```text
article1/
├── Snakefile                       # Snakemake workflow
├── run.sh                          
├── README.md                       
├── GSE139659_IPvsctrl.complete.xls # Authors' published DESeq2 table (reference benchmark)
├── recipes/                        # Custom Apptainer/Singularity recipes
│   ├── Singularity.bowtie_0.12.7
│   ├── Singularity.cutadapt_1.11
│   ├── Singularity.deseq2_1.16
│   ├── Singularity.subread_1.4.6-p3
│   └── build_containers.sh         # Script to build custom .img files locally
└── scripts/
    └── deseq2_analysis.R           # DESeq2 modeling, annotation mapping, and ggplot2 MA-plots
```

---

## Experimental design and data sources

* **Sequencing Reads (SRA SRP227811 / GEO GSE139659):** 6 single-end RNA-Seq libraries downloaded automatically via `fasterq-dump`:
  * **Persisters:** SRR10379721, SRR10379722, SRR10379723
  * **Controls:** SRR10379724, SRR10379725, SRR10379726
* **Reference genome and annotations:**
  * *Staphylococcus aureus* subsp. *aureus* NCTC 8325 chromosome (CP000253.1, FASTA and GFF3 via NCBI)
  * **KEGG BRITE (br:sao00001):** Identifies translation pathway genes and aminoacyl-tRNA synthetases for Fig. 3c
  * **UniProt Proteome (UP000008816):** Maps ordered locus tags (SAOUHSC_*) to primary gene symbols (including pth / SAOUHSC_00487)

---

## Software and containerization

Every processing step runs inside a version-pinned Apptainer/Singularity container hosted on Zenodo:

* **Custom-built containers (`recipes/` $\rightarrow$ [Zenodo record `24558817`](https://zenodo.org/records/24558817)):** Written from scratch for tools whose exact versions were specified in the paper (`cutadapt` v1.11, `bowtie` v0.12.7, `subread` v1.4.6-p3, and `R` v3.4.1 / `DESeq2` v1.16) and were not available in those exact versions on Damona. A helper script (`recipes/build_containers.sh`) is also provided in case Zenodo downloads are unavailable or you prefer to build the `.img` files locally from the `Singularity.*` recipes.
* **Pre-existing containers (Zenodo):** Reused directly from the Damona registry for `sratoolkit` (v3.1.0) and `samtools` (v1.17).

| Workflow step | Tool & version | Source | Container image (Zenodo) |
| :--- | :--- | :--- | :--- |
| SRA download | `sratoolkit` v3.1.0 | Damona registry (latest available) | `zenodo.org/record/10894351/files/sratoolkit_3.1.0.img` |
| Trimming | `cutadapt` v1.11 | Custom recipe (`recipes/`) | `zenodo.org/records/24558817/files/cutadapt_1.11.img` |
| Genome indexing & alignment | `bowtie` v0.12.7 | Custom recipe (`recipes/`) | `zenodo.org/records/24558817/files/bowtie_0.12.7.img` |
| BAM sorting & indexing | `samtools` v1.17 | Damona registry (latest available) | `zenodo.org/record/7987999/files/samtools_1.17_minimap2_2.24.0.img` |
| Read counting | `subread` (`featureCounts`) v1.4.6-p3 | Custom recipe (`recipes/`) | `zenodo.org/records/24558817/files/subread_1.4.6-p3.img` |
| Differential expression & plots | `R` v3.4.1 / `DESeq2` v1.16 | Custom recipe (`recipes/`) | `zenodo.org/records/24558817/files/deseq2_1.16.img` |

---

## How to reproduce

**Navigate to `article1/` and launch `run.sh`:**
   ```bash
   cd article1
   chmod +x run.sh
   ./run.sh
   ```
   *(Optionally pass a custom core count, e.g. `./run.sh 8`, or any extra Snakemake flags.)*

---

## Key outputs

All generated outputs are written under `article1/results/`:

* `results/deseq2/deseq2_results.csv`: Full DESeq2 table (2,967 genes tested; 1,483 DEGs at padj < 0.05: 711 up-regulated and 772 down-regulated in persisters, closely matching the 1,477 DEGs reported by Peyrusson *et al.*).
* `results/plots/fig3c_ma_translation.pdf`: Reproduction of **Fig. 3c** (MA-plot of translation-related genes).
* `results/plots/supp_fig3_ma_all.pdf` — Reproduction of **Supplementary Fig. 3** across all `2,967` genes.
* `results/plots/supp_fig3_ma_all_shrunk.pdf` — Reproduction of **Supplementary Fig. 3** using normal-prior log2FC shrinkage, matching the Sequana profile in the published figure.