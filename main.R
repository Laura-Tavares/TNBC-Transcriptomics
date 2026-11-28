############################################################
# DIFFERENTIAL GENE EXPRESSION ANALYSIS
# HUMAN RNA-SEQ
# TNBC vs. CONTROL
# GEO: GSE264108
############################################################

############################################################
# INSTALLING LIBRARIES
############################################################

# CRAN packages
cran_packages <- c(
  "ggplot2",
  "pheatmap",
  "gplots",
  "ggrepel",
  "dplyr"
)

# Bioconductor packages
bioc_packages <- c(
  "DESeq2",
  "EnhancedVolcano",
  "clusterProfiler",
  "enrichplot",
  "org.Hs.eg.db",
  "GEOquery"
)

# Install missing CRAN packages
missing_cran <- cran_packages[
  !vapply(cran_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_cran) > 0) {
  install.packages(missing_cran)
}

# Install BiocManager if necessary
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

# Install missing Bioconductor packages
missing_bioc <- bioc_packages[
  !vapply(bioc_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_bioc) > 0) {
  BiocManager::install(missing_bioc, ask = FALSE, update = FALSE)
}

############################################################
# LOAD LIBRARIES
############################################################

library(DESeq2)
library(ggplot2)
library(pheatmap)
library(gplots)
library(ggrepel)
library(EnhancedVolcano)
library(clusterProfiler)
library(enrichplot)
library(org.Hs.eg.db)
library(GEOquery)
library(dplyr)

############################################################
# DOWNLOAD GEO DATA
############################################################

geo_accession <- "GSE264108"

# Download supplementary files
getGEOSuppFiles(
  GEO = geo_accession,
  makeDirectory = TRUE
)

############################################################
# IMPORT COUNT MATRIX
############################################################

count_file <- file.path(
  geo_accession,
  paste0(geo_accession, "_readcounts.txt.gz")
)

counts <- read.delim(
  gzfile(count_file),
  header = TRUE,
  check.names = FALSE
)


############################################################
# PREPROCESS GENE IDENTIFIERS
############################################################

# Remove Ensembl version suffixes
counts$ensembl_gene_id <- sub(
  "\\..*",
  "",
  counts$ensembl_gene_id
)

############################################################
# PREPARE COUNT MATRIX
############################################################

# Select sample count columns
count_matrix <- counts[,2:15]

# Assign Ensembl gene IDs as row names
rownames(count_matrix) <- counts$ensembl_gene_id

# Remove missing or empty gene IDs
count_matrix <- count_matrix[
  !is.na(rownames(count_matrix)) &
    rownames(count_matrix) != "",
]

# Remove duplicated gene IDs
count_matrix <- count_matrix[
  !duplicated(rownames(count_matrix)),
]

# Convert count columns to numeric
count_matrix[] <- lapply(
  count_matrix,
  as.numeric
)

# Check count matrix
stopifnot(
  !anyNA(count_matrix),
  all(as.matrix(count_matrix) >= 0),
  all(as.matrix(count_matrix) == floor(as.matrix(count_matrix)))
)

############################################################
# RENAME SAMPLES
############################################################

# Assign sample names
sample_names <- c(
  paste0("TNBC_", 1:7),
  paste0("CT_", 1:7)
)

stopifnot(length(sample_names) == ncol(count_matrix))

colnames(count_matrix) <- sample_names


############################################################
# CREATE SAMPLE METADATA
############################################################

# Define experimental conditions
conditions <- factor(
  c(
    rep("TNBC", 7),
    rep("CT", 7)
  ),
  levels = c("CT", "TNBC")
)

# Create sample metadata table
sampleTable <- data.frame(
  sampleName = colnames(count_matrix),
  condition = conditions,
  row.names = colnames(count_matrix)
)

# Check sample metadata
print(sampleTable)

stopifnot(
  identical(
    rownames(sampleTable),
    colnames(count_matrix)
  )
)

############################################################
# CREATE DESEQ2 OBJECT
############################################################

dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = sampleTable,
  design = ~ condition
)

############################################################
# FILTER LOW-COUNT GENES
############################################################

dds <- dds[rowSums(counts(dds)) > 10, ]

############################################################
# DIFFERENTIAL EXPRESSION ANALYSIS
############################################################

dds <- DESeq(dds)

# Inspect DESeq2 results
resultsNames(dds)

############################################################
# VARIANCE STABILIZING TRANSFORMATION (VST)
############################################################

vst_data <- vst(
  dds,
  blind = FALSE
)

############################################################
# PRINCIPAL COMPONENT ANALYSIS (PCA)
############################################################

pca_plot <- plotPCA(
  vst_data,
  intgroup = "condition"
)

print(pca_plot)


############################################################
# SAMPLE CORRELATION ANALYSIS
############################################################

# Calculate Pearson correlation between samples
sample_correlation <- cor(
  assay(vst_data),
  method = "pearson"
)

# Define sample annotation colors
sample_colors <- c(
  "CT" = "firebrick3",
  "TNBC" = "dodgerblue3"
)[as.character(sampleTable$condition)]

# Generate correlation heatmap
heatmap.2(
  sample_correlation,
  symm = TRUE,
  col = colorRampPalette(
    c("darkblue", "white")
  )(100),
  labCol = colnames(sample_correlation),
  labRow = rownames(sample_correlation),
  distfun = function(x) as.dist(1 - x),
  trace = "none",
  Colv = TRUE,
  cexRow = 0.9,
  cexCol = 0.9,
  key = FALSE,
  font = 2,
  RowSideColors = sample_colors,
  ColSideColors = sample_colors
)


############################################################
# DIFFERENTIAL EXPRESSION RESULTS
############################################################

res <- results(
  dds,
  contrast = c("condition", "TNBC", "CT"),
  alpha = 0.05
)

############################################################
# CALCULATE NORMALIZED COUNTS
############################################################

# Calculate mean normalized counts for each condition
group_means <- sapply(
  levels(dds$condition),
  function(group) {
    rowMeans(
      counts(
        dds,
        normalized = TRUE
      )[, dds$condition == group, drop = FALSE]
    )
  }
)

# Extract normalized counts for all samples
normalized_counts <- counts(
  dds,
  normalized = TRUE
)

############################################################
# COMBINE DIFFERENTIAL EXPRESSION RESULTS
############################################################

results_table <- data.frame(
  as.data.frame(res),
  group_means,
  normalized_counts
)

# Add Ensembl gene identifiers
results_table$ENSEMBL <- rownames(results_table)


############################################################
# GENE ANNOTATION
############################################################

# Convert Ensembl IDs to Gene Symbols
gene_symbols <- AnnotationDbi::mapIds(
  org.Hs.eg.db,
  keys = results_table$ENSEMBL,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)

# Add Gene Symbols to results
results_table$SYMBOL <- unname(gene_symbols)

# Retain Ensembl IDs when no Gene Symbol is available
results_table$SYMBOL[
  is.na(results_table$SYMBOL)
] <- results_table$ENSEMBL[
  is.na(results_table$SYMBOL)
]


############################################################
# EXPORT DIFFERENTIAL EXPRESSION RESULTS
############################################################

write.table(
  results_table,
  file = "DESeq2_all_TNBC_CT.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.csv(
  results_table,
  file = "DESeq2_all_TNBC_CT.csv",
  row.names = FALSE
)

############################################################
# SUMMARY OF DIFFERENTIAL EXPRESSION
############################################################

summary(
  res,
  alpha = 0.05
)

############################################################
# MA PLOT
############################################################

plotMA(
  res,
  ylim = c(-8,8),
  colSig = "red",
  alpha = 0.05
)

############################################################
# VOLCANO PLOT
############################################################

EnhancedVolcano(
  results_table,
  lab = results_table$SYMBOL,
  x = "log2FoldChange",
  y = "padj",
  pCutoff = 0.05,
  FCcutoff = 1,
  ylim = c(0, 8),
  xlim = c(-10, 10)
)


############################################################
# SELECT TOP 100 DIFFERENTIALLY EXPRESSED GENES
############################################################

# Order genes by adjusted p-value
res_ordered <- results_table[
  !is.na(results_table$padj),
]

res_ordered <- res_ordered[
  order(
    res_ordered$padj,
    -abs(res_ordered$log2FoldChange)
  ),
]

# Remove duplicated gene symbols
res_ordered <- res_ordered[
  !duplicated(res_ordered$SYMBOL),
]

# Select up to 100 genes
top100_genes <- head(
  res_ordered$ENSEMBL,
  100
)


############################################################
# PREPARE EXPRESSION MATRIX
############################################################

# Extract VST-transformed expression values
mat_top100 <- assay(vst_data)[
  top100_genes,
  ,
  drop = FALSE
]

# Retrieve corresponding gene symbols
top100_symbols <- results_table$SYMBOL[
  match(
    top100_genes,
    results_table$ENSEMBL
  )
]

# Assign gene symbols as row names
rownames(mat_top100) <- top100_symbols


# Center expression values by gene
mat_top100 <- mat_top100 - rowMeans(mat_top100)


############################################################
# PREPARE SAMPLE ANNOTATION
############################################################

annotation_top100 <- data.frame(
  Condition = sampleTable$condition
)

rownames(annotation_top100) <- rownames(sampleTable)


############################################################
# GENERATE HEATMAP
############################################################


pheatmap(
  mat_top100,
  annotation_col = annotation_top100,
  show_rownames = FALSE,
  show_colnames = TRUE,
  annotation_names_col = FALSE,
  fontsize_col = 9,
  angle_col = 45,
  border_color = NA,
  clustering_method = "complete",
  main = "Top 100 Differentially Expressed Genes"
)


############################################################
# PREPARE GENE ANNOTATION FOR FUNCTIONAL ANALYSIS
############################################################

# Map Ensembl IDs to Entrez Gene IDs
entrez_ids <- AnnotationDbi::mapIds(
  org.Hs.eg.db,
  keys = results_table$ENSEMBL,
  column = "ENTREZID",
  keytype = "ENSEMBL",
  multiVals = "first"
)

# Add Entrez IDs to the results table
results_table$ENTREZID <- unname(entrez_ids)

# Retain genes with valid Entrez IDs
enrichment_df <- results_table[
  !is.na(results_table$ENTREZID) &
    !is.na(results_table$padj) &
    !is.na(results_table$log2FoldChange),
]

# Keep one record per Entrez ID
# Prioritize the most significant record
enrichment_df <- enrichment_df[
  order(enrichment_df$padj),
]

enrichment_df <- enrichment_df[
  !duplicated(enrichment_df$ENTREZID),
]


############################################################
# CREATE RANKED GENE LIST
############################################################

# Use log2 fold change as ranking metric
gene_list <- enrichment_df$log2FoldChange

names(gene_list) <- enrichment_df$ENTREZID

# Sort genes by fold change
gene_list <- sort(
  gene_list,
  decreasing = TRUE
)


############################################################
# DEFINE SIGNIFICANT GENES
############################################################

# Define significance thresholds
padj_cutoff <- 0.05
log2fc_cutoff <- 1

# Identify significantly upregulated genes
up_genes <- enrichment_df$ENTREZID[
  enrichment_df$padj < padj_cutoff &
    enrichment_df$log2FoldChange > log2fc_cutoff
]

# Identify significantly downregulated genes
down_genes <- enrichment_df$ENTREZID[
  enrichment_df$padj < padj_cutoff &
    enrichment_df$log2FoldChange < -log2fc_cutoff
]

# Define background gene universe
gene_universe <- enrichment_df$ENTREZID


############################################################
# HEATMAPS: TOP 10 UP AND TOP 10 DOWN (ORDERED BY PADJ)
############################################################

# Keep genes with valid padj and one record per gene symbol
deg_table <- results_table[!is.na(results_table$padj), ]
deg_table <- deg_table[order(deg_table$padj), ]
deg_table <- deg_table[!duplicated(deg_table$SYMBOL), ]

# Top 10 upregulated genes (most significant first)
top10_up <- head(
  deg_table[
    deg_table$padj < padj_cutoff &
      deg_table$log2FoldChange > log2fc_cutoff,
  ],
  10
)

# Top 10 downregulated genes (most significant first)
top10_down <- head(
  deg_table[
    deg_table$padj < padj_cutoff &
      deg_table$log2FoldChange < -log2fc_cutoff,
  ],
  10
)

# Sample annotation
annotation_heatmap <- data.frame(
  Condition = sampleTable$condition,
  row.names = rownames(sampleTable)
)

# Heatmap function (keeps the padj order of the genes)
plot_top_heatmap <- function(gene_table, plot_title) {
  
  mat <- assay(vst_data)[gene_table$ENSEMBL, , drop = FALSE]
  rownames(mat) <- gene_table$SYMBOL
  
  # Center expression values by gene
  mat <- mat - rowMeans(mat)
  
  pheatmap(
    mat,
    annotation_col = annotation_heatmap,
    cluster_rows = FALSE,          # keep order by padj
    cluster_cols = TRUE,
    show_rownames = TRUE,
    show_colnames = TRUE,
    annotation_names_col = FALSE,
    fontsize_row = 10,
    fontsize_col = 9,
    angle_col = 45,
    border_color = NA,
    main = plot_title
  )
}

cat("Top 10 up:   ", nrow(top10_up), "genes\n")
cat("Top 10 down: ", nrow(top10_down), "genes\n")

plot_top_heatmap(top10_up,   "Top 10 Upregulated Genes")
plot_top_heatmap(top10_down, "Top 10 Downregulated Genes")


############################################################
# COMBINE UP- AND DOWNREGULATED GENES
############################################################

deg_genes <- unique(c(up_genes, down_genes))

cat("Upregulated genes:  ", length(up_genes), "\n")
cat("Downregulated genes:", length(down_genes), "\n")
cat("Total DEGs:         ", length(deg_genes), "\n")


############################################################
# GO ENRICHMENT ANALYSIS AND VISUALIZATION
############################################################

run_go <- function(genes, ont) {
  
  ont_names <- c(
    BP = "Biological Process",
    CC = "Cellular Component",
    MF = "Molecular Function"
  )
  
  plot_title <- paste0("GO ", ont_names[[ont]])
  
  # GO enrichment
  ego <- enrichGO(
    gene          = genes,
    universe      = gene_universe,
    OrgDb         = org.Hs.eg.db,
    keyType       = "ENTREZID",
    ont           = ont,
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.05,
    readable      = TRUE
  )
  
  # Skip if there are no enriched terms
  if (is.null(ego) || nrow(as.data.frame(ego)) == 0) {
    message("No enriched terms found for: ", plot_title)
    return(invisible(NULL))
  }
  
  # Barplot
  print(
    barplot(ego, showCategory = 10) +
      ggtitle(paste0(plot_title))
  )
  
  # Dotplot
  print(
    dotplot(ego, showCategory = 10) +
      ggtitle(paste0(plot_title))
  )
  
  # GO plot (may fail if there are too few terms)
  tryCatch(
    print(
      goplot(ego, showCategory = 5) +
        ggtitle(paste0(plot_title))
    ),
    error = function(e) message("GO plot failed for: ", plot_title)
  )
  
  # Gene-concept network (gene color = log2 fold change)
  print(
    cnetplot(ego, showCategory = 10, foldChange = gene_list) +
      ggtitle(paste0(plot_title))
  )
  
  invisible(ego)
}


############################################################
# RUN GO ANALYSIS: BP, CC AND MF
############################################################

go_bp <- run_go(deg_genes, "BP")
go_cc <- run_go(deg_genes, "CC")
go_mf <- run_go(deg_genes, "MF")


############################################################
# EXPORT GO RESULTS
############################################################

if (!is.null(go_bp)) write.csv(as.data.frame(go_bp), "GO_BP_DEGs.csv", row.names = FALSE)
if (!is.null(go_cc)) write.csv(as.data.frame(go_cc), "GO_CC_DEGs.csv", row.names = FALSE)
if (!is.null(go_mf)) write.csv(as.data.frame(go_mf), "GO_MF_DEGs.csv", row.names = FALSE)
