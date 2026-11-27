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

boxplot_chart_drawer <- function(input_file, output_dir, names, padj_cut, tissues){

  contrasts <- data.frame(
    label = gsub("_", " ", names),
    lfc   = paste0("log2FC_", names),
    padj  = paste0("padj_", names)
  )

  # Conteggio dei geni su e giu' per ogni tessuto e confronto
  counts <- do.call(rbind, lapply(names(tissues), function(t) {
    #file.path(input_dir, paste0("three_groups_", t), "three_groups_results.csv")
    tab <- read.csv(input_file)
    do.call(rbind, lapply(seq_len(nrow(contrasts)), function(i) {
      sig <- !is.na(tab[[contrasts$padj[i]]]) & tab[[contrasts$padj[i]]] < padj_cut
      lfc <- tab[[contrasts$lfc[i]]]
      data.frame(tissue = tissues[[t]], contrast = contrasts$label[i],
                 direction = c("Up", "Down"),
                 n = c(sum(sig & lfc > 0), sum(sig & lfc < 0)))
    }))
  }))

  counts$contrast  <- factor(counts$contrast, levels = contrasts$label)
  counts$direction <- factor(counts$direction, levels = c("Up", "Down"))
  counts$tissue    <- factor(counts$tissue, levels = tissues)
  # Barre "giu'" disegnate verso il basso
  counts$y <- ifelse(counts$direction == "Up", counts$n, -counts$n)

  deg_barplot <- function(d, title) {
    ggplot(d, aes(contrast, y, fill = direction)) +
      geom_col(width = 0.65) +
      geom_text(aes(label = n, vjust = ifelse(direction == "Up", -0.4, 1.4)), size = 3.5) +
      geom_hline(yintercept = 0, color = "grey30") +
      scale_fill_manual(values = c(Up = "firebrick", Down = "steelblue")) +
      scale_y_continuous(labels = abs, expand = expansion(mult = 0.12)) +
      labs(title = title,
           subtitle = paste0("Barplot DESeq2 model, padj < ", padj_cut,
                             "\nUp/Down = higher/lower in the first group of each comparison"),
           x = NULL, y = "Number of DEGs", fill = NULL) +
      theme_bw() +
      theme(axis.text.x = element_text(angle = 20, hjust = 1))
  }

  # Un grafico (e la tabella dei numeri) per tessuto, nella sua cartella
  for (t in names(tissues)) {
    d <- counts[counts$tissue == tissues[[t]], ]
    out_dir <- file.path(input_dir, paste0("three_groups_", t))
    p <- deg_barplot(d, paste0("Differentially expressed genes: ", tissues[[t]]))
    ggsave(file.path(out_dir, "deg_barplot.png"), p, width = 7, height = 5.5)
    write.csv(d[, c("tissue", "contrast", "direction", "n")],
              file.path(out_dir, "deg_counts.csv"), row.names = FALSE)
  }

}


