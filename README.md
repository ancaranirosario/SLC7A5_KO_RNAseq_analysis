# RNA-seq analysis of LAT1/SLC7A5-deficient murine Treg and Th0 cells

This repository contains the R script used for the RNA-seq analysis performed as part of my Master's thesis in Bioinformatics and Biomedical Data Analysis.

## Project overview

This project analyzes transcriptional changes associated with the deletion of LAT1/SLC7A5 in murine CD4+ T cells. The analysis compares Th0 and regulatory T cells (Treg) under wild-type and knockout conditions.

The main objective was to evaluate how the loss of LAT1/SLC7A5 affects the transcriptomic profile of Treg and Th0 cells, with particular focus on differential gene expression and functional enrichment analysis.

## Experimental groups

The RNA-seq analysis included four experimental groups:

- Th0 WT
- Th0 KO
- Treg WT
- Treg KO

Replicates WT1 and KO1 were excluded from the final analysis due to residual Slc7a5 expression in KO samples. Therefore, the final analysis was performed using three biological replicates per group.

## Analysis workflow

The R script includes the following steps:

- Import of the gene count matrix generated with featureCounts
- Sample filtering and metadata generation
- Normalization using DESeq2 size factors
- Principal component analysis (PCA)
- Differential expression analysis with DESeq2
- Log2 fold change shrinkage using apeglm
- MA plots, volcano plots and heatmaps
- Identification of differentially expressed genes (DEGs)
- Intersection analysis of gene sets associated with LAT1/SLC7A5
- Functional enrichment analysis using Gene Ontology (GO)
- GO term reduction using rrvgo
- Export of result tables in CSV and XLSX format

## Input data

The script expects a featureCounts output file located at:

data/gene_counts_hisat2.txt

Raw sequencing files are not included in this repository due to file size and data-sharing restrictions.

## Output files

The script generates several output files, including:

- Normalized count tables
- DESeq2 differential expression result tables
- DEG tables filtered by adjusted p-value and log2 fold change
- PCA plots
- MA plots
- Volcano plots
- Heatmaps
- Gene intersection tables
- GO enrichment results
- rrvgo semantic similarity results

By default, output files are saved in the results/ directory.

## Differential expression criteria

Genes were considered differentially expressed using the following thresholds:

adjusted p-value < 0.05
absolute log2 fold change > 2

## Main comparisons

The main comparisons performed in the analysis were:

- Treg WT vs Th0 WT
- Treg KO vs Treg WT
- Th0 KO vs Th0 WT

These comparisons were used to identify basal transcriptional differences between Treg and Th0 cells, as well as transcriptional changes associated with LAT1/SLC7A5 deletion in each cell type.

## Main script

The main analysis script is:

script/SLC7A5_KO_RNAseq_analysis.R

## Required R packages

The analysis requires the following R packages:

- readr
- dplyr
- tibble
- tidyr
- ggplot2
- DESeq2
- vsn
- pheatmap
- EnhancedVolcano
- apeglm
- devEMF
- openxlsx
- ComplexUpset
- clusterProfiler
- org.Mm.eg.db
- enrichplot
- GOSemSim
- rrvgo
- grid
- patchwork
- biomaRt

## Notes

This repository is intended to document the bioinformatic analysis performed for the Master's thesis. The script was developed for a specific RNA-seq dataset generated from murine Th0 and Treg cells.

Some comments in the script are written in Spanish because the analysis was developed as part of a Spanish-language academic project.

## Author

Rosario M. Ancarani

Master's thesis project  
Master's Degree in Bioinformatics and Biomedical Data Analysis
