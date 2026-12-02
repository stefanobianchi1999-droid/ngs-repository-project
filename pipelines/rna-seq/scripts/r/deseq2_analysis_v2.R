source("pipelines/rna-seq/scripts/r/prep_salmon.R")
source("pipelines/rna-seq/scripts/r/classify_three_patterns.R")

tissues <- snakemake@params[["tissues"]]
padj_cut     <- snakemake@params[["padj_cut"]]
output_dir  <- snakemake@params[["output_dir"]]

prep <- prep_salmon(
  groups     = snakemake@params[["groups"]],
  reference  = snakemake@params[["reference"]],
  tissues    = tissues,
  reps       = snakemake@params[["reps"]],
  gtf_file   = snakemake@input[["gtf"]],
  sample_dir = snakemake@params[["sample_dir"]]
)

# Unpacks prep into plain variables so the generic code below can keep
# using their names.
txi_all <- prep$txi_all
samples <- prep$samples
subset_txi <- prep$subset_txi
symbol_of <- prep$symbol_of
chrom_of <- prep$chrom_of
# Ordine di analisi (controllo per primo), NON l'ordine delle cartelle NP:
# lo usano combn per la direzione dei contrasti e i grafici
groups <- prep$group_levels
group_colors <- setNames(hcl.colors(length(groups), "Dark 3"), groups)

#rm(prep)

# ============================================
# Firma generica (qualsiasi numero di gruppi): per ogni coppia num vs den
#   ">" num piu' alto, "<" num piu' basso, "=" non significativo
#   es. "Bex3KO > WT_Control | Bex3KO_EE = WT_Control | Bex3KO_EE < Bex3KO"
# ============================================
pair_state <- function(r) {
  s <- !is.na(r$padj) & r$padj < padj_cut
  ifelse(!s, "=", ifelse(r$log2FoldChange > 0, ">", "<"))
}

pattern_signature <- function(res, comparisons) {
  parts <- Map(function(r, cmp) paste0(cmp[1], " ", pair_state(r), " ", cmp[2]),
               res, comparisons)
  do.call(paste, c(unname(parts), sep = " | "))
}

PCA_chart_drawer <- function(vsd, groups, tissue, group_colors, output_file) {  
  pca <- plotPCA(vsd, intgroup = "group", returnData = TRUE)
  pct <- round(100 * attr(pca, "percentVar"))
  pca$label <- gsub("_", " ", pca$name)
  p_pca <- ggplot(pca, aes(PC1, PC2, color = group, label = label)) +
    geom_point(size = 4) +
    geom_text(size = 3, vjust = -1.2, show.legend = FALSE) +
    scale_color_manual(values = group_colors, breaks = groups, labels = gsub("_", " ", groups)) +
    xlab(paste0("PC1: ", pct[1], "% variance")) +
    ylab(paste0("PC2: ", pct[2], "% variance")) +
    labs(title = paste0("PCA: ", paste(groups, collapse = " vs "), " (", tissue, ")"), color = "Group") +
    theme_bw()
  ggsave(output_file, p_pca, width = 7.5, height = 5)
}

run_deseq2_analysis <- function(prep, tissue) {
  subfolder_name <- "three_groups_"
  out_dir <- file.path(output_dir, paste0(subfolder_name, tissue))
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  cat("\n========== Three groups:", tissue, "==========\n")

  dds <- dds_salmon_creation(prep, tissue)
  cd  <- as.data.frame(colData(dds))
  lrt <- results(dds, alpha = padj_cut)

  # Contrasti a coppie dallo stesso modello (test di Wald, stesse dispersioni)
  dds_w <- nbinomWaldTest(dds)

  # ---------- PCA ----------
  vsd <- vst(dds, blind = TRUE)
  output_file <- file.path(out_dir, "pca.png")
  PCA_chart_drawer(vsd = vsd, groups = groups, tissue = tissue,
                   group_colors = group_colors, output_file = output_file)

  # Tutte le coppie di gruppi: c(numeratore, denominatore), il denominatore e' il gruppo che viene prima
  # in groups (= group_levels: reference, poi gli altri nell'ordine delle cartelle NP)
  comparisons <- combn(groups, 2, FUN = function(p) c(p[2], p[1]), simplify = FALSE)
  names(comparisons) <- vapply(comparisons, paste, character(1), collapse = "_vs_")

  res <- lapply(comparisons, function(cmp) {
    results(dds_w, contrast = c("group", cmp[1], cmp[2]), alpha = padj_cut)
  })

  block <- Map(function(result, nm) {
    df <- data.frame(
      log2FC = result$log2FoldChange,
      lfcSE  = result$lfcSE,
      stat   = result$stat,
      pvalue = result$pvalue,
      padj   = result$padj
    )
    names(df) <- paste0(names(df), "_", nm)   # es. log2FC_Bex3KO_vs_WT_Control
    df
  }, res, names(res))
  block_df <- do.call(cbind, unname(block))

  tab <- data.frame(
    gene_id   = rownames(lrt),
    gene_name = symbol_of(rownames(lrt)),
    chrom     = chrom_of(rownames(lrt)),
    baseMean  = lrt$baseMean,
    LRT_padj  = lrt$padj
  )
  tab <- cbind(tab, block_df)
  
  #tab$pattern <- ifelse(!is.na(tab$LRT_padj) & tab$LRT_padj < padj_cut,
                        #classify_pattern(ko, ee_wt, ee_ko, tab, names(res)), "Not significant (LRT)")
  
  tab$signature <- ifelse(!is.na(tab$LRT_padj) & tab$LRT_padj < padj_cut,
                          pattern_signature(res, comparisons), "Not significant (LRT)")

  tab <- tab[order(tab$LRT_padj), ]

  file_path_three_groups <- file.path(out_dir, "three_groups_results.csv")
  write.csv(tab, file_path_three_groups, row.names = FALSE)

  file_path_normalized <- file.path(out_dir, "normalized_counts.csv")
  norm_counts <- as.data.frame(counts(dds, normalized = TRUE))
  norm_counts$gene_name <- symbol_of(rownames(norm_counts))
  write.csv(norm_counts, file_path_normalized)

  lrt_sig <- tab[!is.na(tab$LRT_padj) & tab$LRT_padj < padj_cut, ]
  pattern_counts <- table(factor(lrt_sig$pattern, levels = pattern_levels))

  output_texts <- Map(function(result, nm) {
    paste(nm, sum(result$padj < padj_cut, na.rm = TRUE))
  }, res, names(res))
  
  file_path_summary <- file.path(out_dir, "summary.txt")

  capture.output(
    cat("Genes changing among the", length(groups), "groups (LRT padj <", padj_cut, "):", nrow(lrt_sig), "\n\n"),
    print(pattern_counts),
    cat("\nPairwise contrasts (padj <", padj_cut, "):\n"),
    cat(unlist(output_texts), sep = "\n"),
    file = file_path_summary
  )

  file_path_gene_background <- file.path(out_dir, "genes_background.txt")
  # Una lista di geni per pattern (ID Ensembl e simboli)
  for (p in setdiff(pattern_levels, "Other")) {
    sub <- lrt_sig[lrt_sig$pattern == p, ]
    fname <- gsub("[ ,]+", "_", tolower(p))
    writeLines(sub$gene_id,file.path(out_dir, paste0("genes_", fname, ".txt")))
    writeLines(unique(sub$gene_name), file.path(out_dir, paste0("genes_", fname, "_symbols.txt")))
  }
  writeLines(tab$gene_id[!is.na(tab$LRT_padj)], file_path_gene_background)

}

for (tissue in tissues) run_deseq2_analysis(prep, tissue)
