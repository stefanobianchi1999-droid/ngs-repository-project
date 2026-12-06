library(openxlsx)

header_style <- createStyle(textDecoration = "bold", fgFill = "#16233B", fontColour = "#FFFFFF",
                            halign = "center", wrapText = TRUE)
sig_style    <- createStyle(fgFill = "#FCE8E3")

# ---------- README ----------
readme <- data.frame(Item = c(
  "Study", "Model", "Groups", "Tissues", "Analysis",
  "DEG definition", "log2FoldChange", "",
  "Column: gene_id", "Column: gene_name", "Column: chromosome", "Column: baseMean",
  "Column: log2FoldChange", "Column: lfcSE", "Column: stat", "Column: pvalue", "Column: padj",
  "Column: DEG", "Column: direction",
  "Sheets <tissue>_<comparison>", "Sheets <tissue>_all_comparisons", "Column: LRT_padj", "Column: pattern"),
  Description = c(
  "Bex3 knockout mice and environmental enrichment (EE), bulk RNA-seq",
  "Mus musculus, GRCm38 (mm10) transcriptome, Ensembl release 102",
  "WT Control, Bex3KO, Bex3KO EE (n = 3 per group and tissue)",
  "Cerebellum (Cb), Hippocampus (Hc), analysed separately",
  "Salmon quantification, tximport gene-level summarisation, DESeq2 model ~ group per tissue (pairwise Wald tests)",
  "Adjusted p-value (Benjamini-Hochberg) < 0.05",
  "Positive = higher in the first group of the comparison (e.g. Bex3KO in 'Bex3KO vs WT Control')",
  "",
  "Ensembl gene ID", "Gene symbol", "Chromosome (Y-chromosome genes were excluded from the analysis)",
  "Mean of normalised counts across the samples of the tissue",
  "log2 fold change (first group / second group)", "Standard error of the log2 fold change",
  "Wald statistic (log2FoldChange / lfcSE); used to rank genes for GSEA",
  "Raw p-value", "Benjamini-Hochberg adjusted p-value (NA = filtered by DESeq2 independent filtering or outlier)",
  "TRUE if padj < 0.05 (highlighted rows)", "Up / Down in the first group, for DEGs only",
  "All tested genes for one comparison, sorted by padj",
  "All comparisons side by side, plus the LRT test and the expression pattern",
  "Likelihood ratio test: gene changes among at least two of the three groups",
  "Expression pattern across the three groups (e.g. 'KO altered, rescued by EE'), for LRT-significant genes")
)