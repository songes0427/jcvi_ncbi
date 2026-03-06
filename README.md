# JCVI NCBI Ortholog Pipeline

This repository provides a **Snakemake pipeline** to perform pairwise ortholog detection using genome data downloaded from **NCBI**, based on the
[JCVI comparative genomics toolkit](https://github.com/tanghaibao/jcvi).

The pipeline automatically:

1. Downloads genome annotations from **NCBI**
2. Converts CDS identifiers to match JCVI requirements
3. Generates JCVI input files (`.bed`, `.cds`)
4. Runs **pairwise ortholog detection** using `jcvi.compara.catalog`
5. Produces **synteny dotplots**

The pipeline is designed to scale automatically to **multiple species**.

---

# Pipeline Overview

---

# Requirements

The pipeline requires:

- **Snakemake**
- **Docker**

The JCVI software environment is provided through a **Docker image**.

For easier environment setup, you can create a conda environment using:
```
conda env create -f environment.yml -n jcvi_pipeline
conda activate jcvi_pipeline
```


Then pull the Docker image used in the pipeline:
```
docker pull eunsun0427/jcvi_last:latest
```


---

# Installation

Clone the repository:
```
git clone https://github.com/songes0427/jcvi_ncbi.git
cd jcvi_ncbi
```


---

# Input File

The pipeline requires a `species_info.txt` file describing the species to analyze. The file must be tab-separated.
Example:
```
species	name	genome
Convlutriloba macropyga	cmacro	GCF_964194025.1
Symsagittifera roscoffensis	sroscoff	GCF_963678635.1
```

---

# Running the Pipeline

Run the pipeline with:
```
snakemake -j 4
```
