# TNBC Transcriptomics: Differential Gene Expression Analysis

<br>

Bulk RNA-seq analysis of human triple-negative breast cancer (TNBC) and control samples, using the publicly available dataset **GSE264108**.
<br>

## 🧬 Objective

To characterize transcriptional differences between TNBC and control samples, identify differentially expressed genes, and investigate biological processes associated with triple-negative breast cancer.
<br>

## 📊 Dataset

The analysis uses RNA-seq count data from the **GSE264108** dataset available through the NCBI Gene Expression Omnibus (GEO).

Fourteen samples were analyzed:

* 7 TNBC samples
* 7 control samples

The primary comparison was:

**TNBC vs. Control**

## 🔬 Analysis workflow

```text
GEO dataset
     ↓
Raw count matrix
     ↓
Gene ID preprocessing
     ↓
Sample metadata
     ↓
Low-count filtering
     ↓
DESeq2 normalization & differential expression
     ↓
PCA & sample correlation
     ↓
Differential expression visualization
     ↓
Gene annotation
     ↓
GO enrichment analysis
```

## 🧪 Methods & Tools

### Differential expression

* R
* DESeq2
* Adjusted *p*-value < 0.05
* |log2 fold change| > 1

### Visualization

* ggplot2
* EnhancedVolcano
* pheatmap
* gplots
* ggrepel

### Functional analysis

* clusterProfiler
* enrichplot
* org.Hs.eg.db
* Gene Ontology (GO) enrichment — Biological Process (BP)

### Data acquisition

* GEOquery

## 📚 Data source

NCBI Gene Expression Omnibus (GEO):

**GSE264108**

---

*This repository contains an independent analysis of publicly available RNA-seq data and is intended for research and educational purposes.*
