# 🧬 WGS Somatic Variant Analysis Pipeline
Python-based whole-genome sequencing somatic variant analysis pipeline for cancer genomics using GATK Mutect2, BWA, SAMtools, BCFtools and Ensembl VEP.

![Python](https://img.shields.io/badge/Python-3.11-blue)
![GATK](https://img.shields.io/badge/GATK-Mutect2-green)
![Genome](https://img.shields.io/badge/Genome-GRCh38-orange)
![Platform](https://img.shields.io/badge/Platform-Linux%20%7C%20WSL2-lightgrey)
![Domain](https://img.shields.io/badge/Domain-Cancer%20Genomics-red)

## 📌 Overview

A comprehensive Python-based bioinformatics pipeline for **Whole Genome Sequencing (WGS) Somatic Variant Analysis** using matched tumor-normal sequencing data.

This pipeline integrates established bioinformatics tools for sequencing quality control, reference genome alignment, BAM preprocessing, somatic variant calling, contamination estimation, variant filtering, functional annotation and downstream mutation analysis.

The workflow is designed to support cancer genomics research, precision oncology, biomarker discovery and computational analysis of tumor-specific genetic alterations.



<img width="2172" height="724" alt="WGS Somatic Variant Analysis Workflow" src="https://github.com/user-attachments/assets/2af17ed8-76f0-4c6f-bdf6-389ecb4c412d" />




## 🎯 Objectives

- Perform quality assessment of raw sequencing reads.
- Align paired-end reads against the human reference genome (GRCh38).
- Identify somatic single nucleotide variants (SNVs) and small insertions/deletions (Indels).
- Distinguish candidate somatic mutations from germline variants.
- Estimate cross-sample contamination.
- Filter sequencing and read orientation artifacts.
- Perform functional annotation of somatic variants.
- Analyze variant allele frequency (VAF).
- Characterize somatic mutation spectra.
- Generate publication-quality visualizations.

## 🔬 Pipeline Workflow

```mermaid
flowchart TD
    A[Tumor FASTQ] --> C[FastQC and MultiQC]
    B[Normal FASTQ] --> C
    C --> D[BWA-MEM Alignment]
    D --> E[SAMtools Sorting and Indexing]
    E --> F[GATK MarkDuplicates]
    F --> G[Base Quality Score Recalibration]
    G --> H[GATK Mutect2]
    G --> I[Contamination Estimation]
    H --> J[Read Orientation Model]
    H --> K[FilterMutectCalls]
    I --> K
    J --> K
    K --> L[BCFtools PASS Variant Extraction]
    L --> M[Ensembl VEP Annotation]
    L --> N[Python Downstream Analysis]
    M --> O[Somatic Variant Report]
    N --> O
```

## 🛠️ Tools and Technologies

| Tool | Application |
|---|---|
| Python | Pipeline automation and data analysis |
| FastQC | Raw sequencing quality assessment |
| MultiQC | Integrated quality control reporting |
| BWA-MEM | Reference genome alignment |
| SAMtools | BAM sorting and indexing |
| GATK MarkDuplicates | Duplicate read identification |
| GATK BQSR | Base quality score recalibration |
| GATK Mutect2 | Somatic variant calling |
| GATK CalculateContamination | Contamination estimation |
| GATK FilterMutectCalls | Somatic variant filtering |
| BCFtools | VCF processing |
| Ensembl VEP | Functional variant annotation |
| PySAM | VCF file parsing |
| Pandas | Data manipulation |
| Matplotlib | Data visualization |

## 📂 Project Structure

```text
WGS-Somatic-Variant-Analysis/
│
├── data/
│   ├── tumor_R1.fastq.gz
│   ├── tumor_R2.fastq.gz
│   ├── normal_R1.fastq.gz
│   └── normal_R2.fastq.gz
│
├── reference/
│   ├── GRCh38.fa
│   ├── dbsnp.vcf.gz
│   ├── known_indels.vcf.gz
│   ├── germline_resource.vcf.gz
│   └── panel_of_normals.vcf.gz
│
├── results/
│   ├── qc/
│   ├── bam/
│   ├── variants/
│   ├── annotation/
│   └── plots/
│
├── wgs_somatic.py
└── README.md
```

## ⚙️ Installation

### Create a Conda environment

```bash
conda create -n wgs_somatic \
-c conda-forge -c bioconda \
python=3.11 fastqc multiqc bwa samtools \
gatk4 bcftools ensembl-vep pysam \
pandas matplotlib -y
```

### Activate the environment

```bash
conda activate wgs_somatic
```

### Install Ensembl VEP cache

```bash
vep_install -a c -s homo_sapiens -y GRCh38
```

Ensure that the VEP cache version is compatible with the installed VEP release.

## 📥 Input Data

The pipeline requires paired-end whole-genome sequencing reads from matched tumor and normal samples.

| Input | Description |
|---|---|
| tumor_R1.fastq.gz | Tumor forward reads |
| tumor_R2.fastq.gz | Tumor reverse reads |
| normal_R1.fastq.gz | Normal forward reads |
| normal_R2.fastq.gz | Normal reverse reads |
| GRCh38.fa | Human reference genome |
| dbsnp.vcf.gz | Known genetic variants |
| known_indels.vcf.gz | Known insertion/deletion sites |
| germline_resource.vcf.gz | Population allele frequency resource |
| panel_of_normals.vcf.gz | Panel of normal samples |

All reference resources must use compatible genome builds and chromosome naming conventions. Compressed VCF resources must be indexed.

### Reference Data Resources

- [NCBI Sequence Read Archive](https://www.ncbi.nlm.nih.gov/sra)
- [European Nucleotide Archive](https://www.ebi.ac.uk/ena/browser/home)
- [GDC Cancer Genomics Data Portal](https://portal.gdc.cancer.gov/)
- [GATK Resource Bundle](https://gatk.broadinstitute.org/)
- [Ensembl Genome Browser](https://www.ensembl.org/)
- [gnomAD](https://gnomad.broadinstitute.org/)

## 🚀 Running the Pipeline

Configure the input FASTQ files, reference genome, resource files and computational parameters in `wgs_somatic.py`.

```python
THREADS = 16

REFERENCE = "reference/GRCh38.fa"

DBSNP = "reference/dbsnp.vcf.gz"

KNOWN_INDELS = "reference/known_indels.vcf.gz"

GERMLINE = "reference/germline_resource.vcf.gz"

PON = "reference/panel_of_normals.vcf.gz"
```

Execute the pipeline:

```bash
python wgs_somatic.py
```

The pipeline automatically creates the required output directories and executes each analysis stage sequentially.

## 🧪 Analysis Modules

### 1. Quality Control

Assessment of raw sequencing reads using FastQC and MultiQC.

- Per-base sequence quality
- GC content
- Sequence duplication levels
- Adapter contamination
- Sequence length distribution

### 2. Reference Genome Alignment

Alignment of tumor and normal sequencing reads against the GRCh38 human reference genome using BWA-MEM.

### 3. BAM Preprocessing

- Coordinate sorting
- BAM indexing
- Duplicate marking
- Base quality score recalibration

### 4. Somatic Variant Calling

GATK Mutect2 identifies candidate somatic SNVs and small Indels using matched tumor-normal sequencing data, population allele frequencies and a panel of normals.

### 5. Variant Filtering

Candidate variants are filtered using contamination estimates, read orientation models and GATK FilterMutectCalls.

Variants marked as `PASS` are extracted using BCFtools.

### 6. Functional Annotation

Ensembl Variant Effect Predictor provides:

- Gene symbols
- Transcript identifiers
- Variant consequences
- Protein alterations
- HGVS nomenclature
- SIFT predictions
- PolyPhen predictions
- Population allele frequencies

### 7. Downstream Analysis

Python-based downstream analysis includes:

- Somatic variant classification
- SNV and Indel distribution
- Variant allele frequency analysis
- Six-class base substitution spectrum
- Optional mutation burden calculation using callable genomic territory

## 📊 Expected Results

| Output | Description |
|---|---|
| `multiqc_report.html` | Integrated quality control report |
| `Tumor.recal.bam` | Processed tumor alignment |
| `Normal.recal.bam` | Processed normal alignment |
| `somatic.raw.vcf.gz` | Raw somatic variants |
| `somatic.filtered.vcf.gz` | Filtered somatic variants |
| `somatic.pass.vcf.gz` | PASS somatic variants |
| `somatic_annotated.tsv` | Functional annotation |
| `somatic_variants.csv` | Somatic variant summary |
| `mutation_spectrum.csv` | Base substitution counts |
| `variant_distribution.png` | Variant distribution plot |
| `vaf_distribution.png` | Variant allele frequency plot |
| `mutation_spectrum.png` | Somatic mutation spectrum plot |

## 📈 Data Visualization

The pipeline generates high-resolution visualizations for downstream interpretation and scientific reporting.

### Somatic Variant Distribution

Classification of identified somatic variants into SNVs, insertions, deletions and complex variants.

### Variant Allele Frequency Distribution

Analysis of the relative abundance of alternative alleles in tumor sequencing data, supporting investigations of tumor heterogeneity and clonality.

### Somatic Mutation Spectrum

Classification of single nucleotide substitutions into six standard categories:

- C>A
- C>G
- C>T
- T>A
- T>C
- T>G

## 🧬 Applications

- Cancer genomics and computational oncology
- Precision medicine research
- Somatic mutation profiling
- Cancer biomarker discovery
- Tumor heterogeneity analysis
- Cancer driver mutation investigation
- Potential therapeutic target identification
- Comparative cancer genome analysis
- Translational bioinformatics research

## 🔮 Future Enhancements

| Analysis | Potential Tools |
|---|---|
| Copy number variation | FACETS, ASCAT |
| Structural variant detection | Manta, GRIDSS |
| Mutational signature analysis | SigProfilerExtractor |
| Cancer driver gene identification | IntOGen, dNdScv |
| Microsatellite instability | MSIsensor |
| Tumor clonality | PyClone-VI |
| Oncoplot visualization | Maftools |
| Cancer variant interpretation | OncoKB, COSMIC |
| Workflow automation | Nextflow, Snakemake |
| Containerization | Docker, Apptainer |
| Interactive dashboard | Streamlit, Plotly |
| Machine learning | Scikit-learn, PyTorch |

## 💻 System Requirements

| Component | Recommended |
|---|---|
| Operating system | Linux / Ubuntu / WSL2 |
| Python | 3.11 |
| CPU | 16–32 cores |
| RAM | 64–128 GB |
| Storage | 500 GB–1 TB or more |
| Reference genome | GRCh38 |

Computational requirements depend on sequencing depth, genome coverage, input file size and the number of samples.

## 📚 References

1. [GATK Mutect2 Documentation](https://gatk.broadinstitute.org/)
2. [BWA – Burrows-Wheeler Aligner](https://github.com/lh3/bwa)
3. [SAMtools and BCFtools](https://www.htslib.org/)
4. [Ensembl Variant Effect Predictor](https://www.ensembl.org/info/docs/tools/vep/index.html)
5. [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/)
6. [MultiQC](https://multiqc.info/)
7. [PySAM Documentation](https://pysam.readthedocs.io/)
8. [COSMIC – Catalogue of Somatic Mutations in Cancer](https://cancer.sanger.ac.uk/cosmic)

## 👩‍🔬 Author

**Dr. Nilofer Shaikh**

Research interests:

Cancer Genomics | Bioinformatics | Computational Biology | Multi-Omics | Precision Oncology | Drug Discovery | Artificial Intelligence in Healthcare

- [Google Scholar](https://scholar.google.com/citations?user=iH5LZyUAAAAJ&hl=en)
- [YouTube – Future Omics: Bioinformatics Made Easy](https://www.youtube.com/@Bioinformatics_Made_Easy)

## 🤝 Contributing

Contributions, suggestions, feature requests and improvements are welcome. Feel free to fork the repository and submit a pull request.

## ⚠️ Disclaimer

This pipeline is intended for research and educational purposes. It is a workflow template that requires validation using appropriate sequencing datasets and reference resources. It is not intended for direct clinical diagnosis or treatment decisions.

The current implementation focuses on somatic SNVs and small Indels. Structural variants, copy number alterations and clinical-grade tumor mutational burden require additional validated workflows.

## ⭐ Support

If you find this repository useful, consider giving it a star and sharing it with the bioinformatics research community.

### Follow Future Omics — Bioinformatics Made Easy

[Subscribe to our YouTube channel](https://www.youtube.com/@Bioinformatics_Made_Easy?sub_confirmation=1) for tutorials on bioinformatics, cancer genomics, next-generation sequencing, multi-omics data analysis and computational biology.

**Making Bioinformatics Accessible to Everyone.**

---

`Bioinformatics` `Cancer Genomics` `WGS` `Somatic Variants` `GATK` `Mutect2` `Python` `NGS` `Precision Oncology` `Computational Biology` `Future Omics`
