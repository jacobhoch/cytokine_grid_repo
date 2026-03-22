# Macrophage transcriptional plasticity to cytokines
This repo contains data and code to recreate cytokine grid analysis

## Requirements
Python requirements can be installed using:
'''bash
pip install -r requirements_python.txt
'''

R requirements are located in 'requirements_R.txt'

## Structure
Raw gene expression data lives in 'data/raw_counts'. Normalized counts live in 'data/normalized_counts'. Outputs from differential expression analysis lives in 'data/DE_results/{experiment name}' and is organzed by comparison. Code lives in 'src'.

## Usage
Figures, tables, and intermediates have 'make' targets when positioned at the top-level directory. Remake the each output using the following commands:


Normalized counts (as .csv files)

make normalized_counts
```bash
make normalied_counts
```
Differential expression tables
```bash
make DE_tables
```
All main figures
```bash
make fig
```
All supplementary figures
```bash
make sfigs
```

contact: jacobhoc@mit.edu
