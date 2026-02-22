# TP53 Mutation Impact in TCGA-LUAD

## Project Overview

This project investigates the transcriptomic and clinical impact of TP53 mutations in lung adenocarcinoma (TCGA-LUAD).

## Objectives

- Identify differentially expressed genes between TP53 mutant and wild-type tumors
- Perform functional enrichment analysis (GO, KEGG, Hallmark)
- Evaluate survival differences using Kaplan-Meier analysis
- Visualize transcriptomic clustering using heatmap

## Dataset

- TCGA-LUAD RNA-seq data
- Mutation Annotation Format (MAF) file
- Primary tumor samples only

## Methods

1. Data download using TCGAbiolinks
2. Differential expression analysis with DESeq2
3. Functional enrichment using clusterProfiler
4. Gene set enrichment analysis (Hallmark)
5. Kaplan-Meier survival analysis
6. Heatmap clustering of top 50 DE genes

## Key Findings

- TP53 mutation induces large-scale transcriptomic reprogramming.
- Activation of cell cycle, MYC, and mTOR pathways.
- Metabolic and developmental program enrichment.
- Trend toward poorer overall survival (p = 0.057).
- Clear transcriptomic segregation in heatmap clustering.

## Software

- R 4.4.x
- DESeq2
- TCGAbiolinks
- clusterProfiler
- msigdbr
- survival / survminer
- pheatmap

## Author

Yahya Baroudi 
Master in Genomics & Bioinformatics
