library(DESeq2)
library(ggplot2)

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

deg_barplot_drawer <- function(tab, contrast_names, padj_cut, tissue, out_dir) {

  contrasts <- data.frame(
    label = gsub("_", " ", contrast_names),
    lfc   = paste0("log2FC_", contrast_names),
    padj  = paste0("padj_", contrast_names)
  )

  # Geni su e giu' per ogni confronto (un solo tessuto)
  counts <- do.call(rbind, lapply(seq_len(nrow(contrasts)), function(i) {
    sig <- !is.na(tab[[contrasts$padj[i]]]) & tab[[contrasts$padj[i]]] < padj_cut
    lfc <- tab[[contrasts$lfc[i]]]
    data.frame(contrast  = contrasts$label[i],
               direction = c("Up", "Down"),
               n         = c(sum(sig & lfc > 0), sum(sig & lfc < 0)))
  }))

  counts$contrast  <- factor(counts$contrast, levels = contrasts$label)
  counts$direction <- factor(counts$direction, levels = c("Up", "Down"))
  # Barre "giu'" disegnate verso il basso
  counts$y <- ifelse(counts$direction == "Up", counts$n, -counts$n)

  p <- ggplot(counts, aes(contrast, y, fill = direction)) +
    geom_col(width = 0.65) +
    geom_text(aes(label = n, vjust = ifelse(direction == "Up", -0.4, 1.4)), size = 3.5) +
    geom_hline(yintercept = 0, color = "grey30") +
    scale_fill_manual(values = c(Up = "firebrick", Down = "steelblue")) +
    scale_y_continuous(labels = abs, expand = expansion(mult = 0.12)) +
    labs(title = paste0("Differentially expressed genes: ", tissue),
         subtitle = paste0("DESeq2, padj < ", padj_cut,
                           "\nUp/Down = higher/lower in the first group of each comparison"),
         x = NULL, y = "Number of DEGs", fill = NULL) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 20, hjust = 1))

  ggsave(file.path(out_dir, "deg_barplot.png"), p, width = 7, height = 5.5)
  write.csv(counts[, c("contrast", "direction", "n")],
            file.path(out_dir, "deg_counts.csv"), row.names = FALSE)
}
