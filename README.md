# Automated Nextflow RNA-Seq Pipeline

A scalable, fully reproducible Nextflow workflow for bulk RNA-sequencing downstream analysis. This pipeline automates everything from raw count processing to differential gene expression (DGE), pathway enrichment, and automated .docx reporting.

## 🚀 Pipeline Overview

This repository provides an end-to-end computational biology workflow designed to seamlessly process large transcriptomic datasets. A defining feature of this pipeline is its dual-input flexibility: by switching a single command-line parameter, it can act as a standalone downstream tool (processing raw alignment BAM files) OR seamlessly ingest pre-calculated count matrices directly from the standard nf-core/rnaseq pipeline.

By utilizing Nextflow, the workflow ensures robust environment management, parallel job execution, and strict version control across diverse computing environments.

**Key Features:**
* **Dual-Input Capability:** Process raw BAMs or integrate perfectly with `nf-core` outputs via a simple `--pipeline` flag.
* **Scalability:** Easily handles multiple samples across different experimental conditions.
* **Reproducibility:** Fully managed Conda environment (`environment.yml`) containing all R and Python dependencies.
* **Automated Reporting:** Generates a compiled, publication-ready Word document summarizing the methodology, outputs, and visualizations.

---

## 🔬 Example Dataset & Biological Context

The example report and outputs provided in this repository (`examples/`) demonstrate the pipeline's capabilities using real biological data. The dataset investigates the mechanisms of airway hyperresponsiveness and asthma by profiling RNA expression in airway smooth muscle cells.

### Experimental Design
The data consists of paired-end bulk RNA-seq samples split into two biological conditions:

| Condition | SRR Accession Codes |
| :--- | :--- |
| **Control (Untreated)** | `SRR1039508`, `SRR1039512`, `SRR1039516` |
| **Treated (Dexamethasone)** | `SRR1039509`, `SRR1039513`, `SRR1039517` |

**Reference Data Study:**
> Panganiban, R.A.M., Yang, Z., Sun, M. *et al.* Antagonizing cholecystokinin A receptor in the lung attenuates obesity-induced airway hyperresponsiveness. *Nat Commun* **14**, 47 (2023). [https://pmc.ncbi.nlm.nih.gov/articles/PMC9813361/](https://pmc.ncbi.nlm.nih.gov/articles/PMC9813361/)

### Expected Transcriptomic Response
Dexamethasone is a potent synthetic glucocorticoid widely used to treat inflammatory diseases like asthma. When analyzing the Differential Gene Expression (DGE) and pathway enrichment outputs from this pipeline, the expected biological signature includes:

* **Downregulation:** Strong suppression of pro-inflammatory and immune response signaling pathways. Specific significant markers in this dataset include the suppression of TNF-induced proteins (e.g., *TNFAIP6*) and related interleukins (e.g., *IL12A*, *IL34*).
* **Upregulation:** Activation of classic glucocorticoid receptor target genes (such as *FKBP5* and *TSC22D3/GILZ*), which mediate anti-inflammatory effects.

This pronounced transcriptomic shift provides a robust biological signal for validating the pipeline's analytical and reporting accuracy.

---

## ⚙️ Prerequisites

To execute this pipeline, ensure your system has the following installed:
* Linux/Unix operating system
* [Nextflow](https://www.nextflow.io/) (`>=21.04.0`)
* [Conda](https://docs.conda.io/en/latest/miniconda.html) or Mamba for dependency management

The pipeline will automatically construct its environment from the provided `environment.yml`.

---

## 💻 Usage

The pipeline is highly parameterized to accommodate different starting points.

**Option 1: Standard Run (Using nf-core/rnaseq outputs)**
If you have already processed your data through `nf-core/rnaseq`, the pipeline can directly ingest your count data:

```bash
nextflow run main.nf \
    --pipeline nextflow \
    --nf_counts /absolute/path/to/nf-core/results/star_salmon/salmon.merged.gene_counts.tsv \
    -resume
```
**Option 2: Custom Run (Using raw BAM files)**
If you are starting from aligned BAM files, you can use the custom pipeline option and provide your reference GTF:

```bash
nextflow run main.nf \
    --pipeline custom \
    --bam_dir /absolute/path/to/bams \
    --gtf /absolute/path/to/reference/GRCh38.gtf \
    -resume
```

---

## 🧬 Pipeline Architecture

The workflow executes the following analytical steps in sequence:

1. **Feature Extraction:** Maps BAM files against the provided GTF reference (if using the `custom` pipeline).
2. **Quality Control & Filtering:** Removes low-expression genes based on configured thresholds.
3. **Normalization:** Calculates Transcripts Per Million (TPM) for cross-sample comparison.
4. **Differential Expression:** Implements robust statistical testing (e.g., edgeR/DESeq2) to identify significantly altered genes.
5. **Pathway Enrichment:** Maps significant genes to GO (Gene Ontology) and KEGG pathways.
6. **Data Visualization:** Automatically generates PCA, Volcano plots, MA plots, and hierarchical clustering heatmaps.
7. **Report Compilation:** Aggregates all tables, metadata, and plots into a final `RNAseq_Analysis_Report.docx`.

---

## 📂 Output Directory Structure

Upon completion, the pipeline outputs a structured directory containing all intermediate and final analytical products:

```text
results/
├── annotated/    # Count matrices mapped to standard gene symbols
├── counts/       # Raw count matrices and transcript length data
├── dge/          # Complete differential expression statistical tables
├── enrichment/   # GO (BP, CC, MF) and KEGG enrichment data and dotplots
├── filtered/     # Low-expression filtered counts and sample metadata
├── plots/        # High-resolution PCA, Volcano, MA, and sample heatmaps
├── tpm/          # Normalized TPM expression matrices
└── report/       # Final automated RNAseq_Analysis_Report.docx
```

---

## 📊 Example Output

To view the final output format without running the pipeline, please see the pre-compiled `Example_RNAseq_Analysis_Report.docx` located in the `examples/` directory of this repository.
