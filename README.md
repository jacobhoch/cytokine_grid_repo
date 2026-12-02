# Macrophage transcriptional plasticity to cytokines
This repo contains data and code to recreate cytokine grid analysis

link to [preprint](https://doi.org/10.64898/2026.11.14.765729 "bioRxiv")

## Requirements
Python requirements can be installed using:
```bash
pip install -r src/requirements_python.txt
```

R requirements are located in [src/requirements_R.txt](src/requirements_R.txt)

## Structure
Raw gene expression data lives in `data/raw_counts`. Normalized counts live in `data/normalized_counts`. Outputs from differential expression analysis lives in `data/DE_results/{experiment name}`. Code lives in `src` and is organized by experiment. Preprocessing code lives in `src/proc`.

## Usage
Figures, tables, and intermediates have `make` targets when positioned at the top-level directory. Remake each output using the following commands, as relevant examples:


Normalized counts (as .csv files)
```bash
make normalized_counts
```
Differential expression tables
```bash
make DE_tables
```
All main figures or supplementary figures
```bash
make fig
make sfigs
```

#### contact: jacobhoc@mit.edu
