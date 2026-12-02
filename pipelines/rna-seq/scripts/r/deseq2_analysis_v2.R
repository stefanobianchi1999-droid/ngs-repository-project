source("pipelines/rna-seq/scripts/r/prep_salmon.R")
source("pipelines/rna-seq/scripts/r/classify_three_patterns.R")
library(ggrepel)   # etichette che non si sovrappongono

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

# ============================================
# PCA con ellissi attorno a ogni gruppo
# Le ellissi RACCHIUDONO i campioni di ogni gruppo (come nei report del laboratorio):
# con 3 animali per gruppo un'ellisse di confidenza al 95% non si puo' calcolare.
# VST (blind) e 500 geni piu' variabili (default di plotPCA).
# ============================================

# Ellisse che racchiude i punti di un gruppo: centro = media, assi dalla covarianza,
# scalata perche' il punto piu' lontano stia sul bordo, piu' un margine del 25%
enclosing_ellipse <- function(x, y, pad = 1.25, n = 100) {
  pts <- cbind(x, y)
  ctr <- colMeans(pts)
  S <- cov(pts)
  S <- S + diag(1e-6 * max(diag(S), 1), 2)   # evita matrici singolari (punti allineati)
  d <- sqrt(max(mahalanobis(pts, ctr, S)))
  e <- eigen(S)
  t <- seq(0, 2 * pi, length.out = n)
  circle <- rbind(cos(t), sin(t))
  shape <- e$vectors %*% diag(sqrt(pmax(e$values, 0))) %*% circle * d * pad
  data.frame(x = ctr[1] + shape[1, ], y = ctr[2] + shape[2, ])
}

# Un'ellisse per ogni livello di `by` (servono almeno 3 campioni per la covarianza)
ellipses_for <- function(pca, by) {
  do.call(rbind, lapply(split(pca, pca[[by]], drop = TRUE), function(d) {
    if (nrow(d) < 3) return(NULL)
    el <- enclosing_ellipse(d$PC1, d$PC2)
    el[[by]] <- d[[by]][1]
    el
  }))
}

pca_axes <- function(pct) {
  list(xlab(paste0("PC1: ", pct[1], "% variance")),
       ylab(paste0("PC2: ", pct[2], "% variance")))
}

# PCA di un tessuto: un colore e un'ellisse per gruppo, etichette dei campioni
PCA_chart_drawer <- function(vsd, groups, group_colors, tissue, output_file) {
  pca <- plotPCA(vsd, intgroup = "group", returnData = TRUE)
  pct <- round(100 * attr(pca, "percentVar"))
  pca$group <- factor(colData(vsd)[pca$name, "group"], levels = groups)
  pca$label <- gsub("_", " ", pca$name)
  el <- ellipses_for(pca, "group")

  p <- ggplot(pca, aes(PC1, PC2, color = group))
  if (!is.null(el)) {
    p <- p + geom_polygon(data = el, aes(x, y, fill = group), alpha = 0.12, linewidth = 0.7)
  }
  p <- p +
    geom_point(size = 4) +
    geom_text_repel(aes(label = label), size = 3.4, box.padding = 0.6, min.segment.length = 0,
                    seed = 1, show.legend = FALSE) +
    scale_color_manual(values = group_colors, breaks = groups, labels = gsub("_", " ", groups)) +
    scale_fill_manual(values = group_colors, breaks = groups, labels = gsub("_", " ", groups)) +
    pca_axes(pct) +
    labs(title = paste0("PCA: ", tissue),
         subtitle = "VST, 500 most variable genes; ellipses enclose the samples of each group",
         color = "Group", fill = "Group") +
    theme_bw() + theme(plot.title.position = "plot")
  ggsave(output_file, p, width = 8, height = 6)
  cat(tissue, ": PC1", pct[1], "% - PC2", pct[2], "%\n")
}

# PCA di tutti i campioni: colore = gruppo, forma = tessuto, un'ellisse per gruppo x tessuto
PCA_all_samples_drawer <- function(prep, groups, group_colors, output_file) {
  cd <- prep$samples
  cd$group <- factor(cd$group, levels = groups)
  # Stesso filtro di dds_salmon_creation(); design ~ 1: serve solo la trasformazione
  dds <- DESeqDataSetFromTximport(prep$txi_all, colData = cd, design = ~ 1)
  dds <- dds[rowSums(counts(dds) >= 10) >= 3, ]
  dds <- dds[!prep$chrom_of(rownames(dds)) %in% "Y", ]
  vsd <- vst(dds, blind = TRUE)

  pca <- plotPCA(vsd, intgroup = c("group", "tissue"), returnData = TRUE)
  pct <- round(100 * attr(pca, "percentVar"))
  # plotPCA sovrascrive la colonna "group" con gruppo:tessuto -> la ricostruisco
  pca$Group  <- factor(cd[pca$name, "group"], levels = groups)
  pca$Tissue <- factor(cd[pca$name, "tissue"], levels = unique(cd$tissue))
  pca$cond   <- paste(pca$Group, pca$Tissue, sep = "|")
  el <- ellipses_for(pca, "cond")

  p <- ggplot(pca, aes(PC1, PC2, color = Group))
  if (!is.null(el)) {
    el$Group <- factor(sub("[|].*$", "", el$cond), levels = groups)
    p <- p + geom_polygon(data = el, aes(x, y, group = cond, fill = Group),
                          alpha = 0.10, linewidth = 0.6)
  }
  p <- p +
    geom_point(aes(shape = Tissue), size = 4) +
    scale_color_manual(values = group_colors, breaks = groups, labels = gsub("_", " ", groups)) +
    scale_fill_manual(values = group_colors, breaks = groups, labels = gsub("_", " ", groups)) +
    pca_axes(pct) +
    labs(title = "PCA: all samples",
         subtitle = "VST, 500 most variable genes; ellipses enclose each group within each tissue",
         color = "Group", fill = "Group", shape = "Tissue") +
    theme_bw() + theme(plot.title.position = "plot")
  ggsave(output_file, p, width = 8, height = 6)
  cat("All samples: PC1", pct[1], "% - PC2", pct[2], "%\n")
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
  PCA_chart_drawer(vsd = vsd, groups = groups, group_colors = group_colors,
                   tissue = tissue, output_file = file.path(out_dir, "pca.png"))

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

# ---------- PCA di tutti i campioni (tutti i tessuti insieme) ----------
PCA_all_samples_drawer(prep = prep, groups = groups, group_colors = group_colors,
                       output_file = file.path(output_dir, "pca_all_samples.png"))
