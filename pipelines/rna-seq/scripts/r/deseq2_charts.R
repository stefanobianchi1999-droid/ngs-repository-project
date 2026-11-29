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


deseq2_charts_drawer <- function(out_dir, groups, tissue, vsd, group_colors, tab, constrast_names, padj_cut){
  

  # # Il diagramma di Venn e il barplot dei DEG si creano con three_groups_venn.R e
  # # three_groups_barplot.R, che leggono three_groups_results.csv

  # ---------- Barplot dei DEG ----------
  deg_barplot_drawer(tab = tab, contrast_names = constrast_names, padj_cut = padj_cut,
                     tissue = tissue, out_dir = out_dir)

  # # ---------- Heatmap dei geni LRT, ordinati per pattern ----------
  # hm_genes <- lrt_sig[!lrt_sig$pattern %in% c("Other", "LRT only"), ]
  # if (nrow(hm_genes) > 0) {
  #   mat <- assay(vsd)[hm_genes$gene_id, , drop = FALSE]
  #   z <- t(scale(t(mat)))
  #   ord_samples <- cd$sample[order(cd$group)]
  #   ord_genes <- hm_genes$gene_id[order(factor(hm_genes$pattern, levels = pattern_levels),
  #                                       -hm_genes$log2FC_Bex3KO_vs_WT)]
  #   hm <- data.frame(
  #     gene    = rep(ord_genes, times = length(ord_samples)),
  #     sample  = rep(ord_samples, each = length(ord_genes)),
  #     z       = as.vector(z[ord_genes, ord_samples]),
  #     pattern = rep(hm_genes$pattern[match(ord_genes, hm_genes$gene_id)], times = length(ord_samples))
  #   )
  #   hm$gene    <- factor(hm$gene, levels = rev(ord_genes))
  #   hm$sample  <- factor(gsub("_", " ", hm$sample), levels = gsub("_", " ", ord_samples))
  #   hm$pattern <- factor(hm$pattern, levels = pattern_levels)
  #   hm$z <- pmax(pmin(hm$z, 2), -2)
  #   p_hm <- ggplot(hm, aes(sample, gene, fill = z)) +
  #     geom_tile() +
  #     facet_grid(pattern ~ ., scales = "free_y", space = "free_y",
  #                labeller = label_wrap_gen(width = 16)) +
  #     scale_fill_gradient2(low = "steelblue", mid = "white", high = "firebrick", name = "z-score") +
  #     labs(title = paste0("Genes changing among groups, by pattern (", tissue, ")"), x = NULL, y = NULL) +
  #     theme_minimal() +
  #     theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
  #           axis.text.x = element_text(angle = 45, hjust = 1),
  #           strip.text.y = element_text(angle = 0, hjust = 0), panel.grid = element_blank())
  #   ggsave(file.path(out_dir, "heatmap_patterns.png"), p_hm, width = 8, height = 9, bg = "white")

  #   # ---------- Andamento medio di ogni pattern (z-score medio per gruppo) ----------
  #   zm <- sapply(groups, function(g) rowMeans(z[, cd$sample[cd$group == g], drop = FALSE]))
  #   traj <- data.frame(
  #     gene    = rep(rownames(zm), times = 3),
  #     group   = factor(rep(groups, each = nrow(zm)), levels = groups),
  #     z       = as.vector(zm),
  #     pattern = factor(rep(hm_genes$pattern[match(rownames(zm), hm_genes$gene_id)], times = 3),
  #                      levels = pattern_levels)
  #   )
  #   # Up/Down: per i pattern con effetto KO uso KO vs WT, altrimenti la direzione dell'EE
  #   hg <- hm_genes[match(rownames(zm), hm_genes$gene_id), ]
  #   ref_lfc <- ifelse(grepl("^KO altered", hg$pattern), hg$log2FC_Bex3KO_vs_WT,
  #              ifelse(hg$pattern == "KO vs EE only (WT in between)", hg$log2FC_Bex3KO_EE_vs_Bex3KO,
  #                     hg$log2FC_Bex3KO_EE_vs_WT))
  #   traj$direction <- rep(ifelse(ref_lfc > 0, "Up", "Down"), times = 3)
  #   n_lab <- aggregate(gene ~ pattern + direction, data = traj[traj$group == "WT_Control", ], FUN = length)
  #   n_lab$label <- paste0("n = ", n_lab$gene)
  #   p_traj <- ggplot(traj, aes(group, z, group = gene)) +
  #     geom_line(alpha = 0.08, color = "grey40") +
  #     stat_summary(aes(group = 1), fun = mean, geom = "line", linewidth = 1.3, color = "black") +
  #     stat_summary(aes(group = 1, color = group), fun = mean, geom = "point", size = 3) +
  #     geom_text(data = n_lab, aes(x = 2, y = 2.3, label = label), inherit.aes = FALSE, size = 3) +
  #     facet_grid(direction ~ pattern, labeller = labeller(pattern = label_wrap_gen(width = 16))) +
  #     scale_color_manual(values = group_colors, guide = "none") +
  #     scale_x_discrete(labels = c("WT", "KO", "KO EE")) +
  #     coord_cartesian(ylim = c(-2.5, 2.5)) +
  #     labs(title = paste0("Expression patterns across groups (", tissue, ")"),
  #          x = NULL, y = "Mean z-score (VST)") +
  #     theme_bw()
  #   ggsave(file.path(out_dir, "pattern_profiles.png"), p_traj, width = 14, height = 5.5)
  # }

  # # ---------- Boxplot dei geni piu' significativi per i pattern principali ----------
  # top <- do.call(rbind, lapply(c("KO altered, rescued by EE", "KO altered, not rescued", "EE-specific",
  #                                "KO vs EE only (WT in between)"),
  #                              function(p) head(lrt_sig[lrt_sig$pattern == p, ], 4)))
  # # (pattern principali: rescued, not rescued, EE-specific)
  # if (!is.null(top) && nrow(top) > 0) {
  #   nc <- counts(dds, normalized = TRUE)[top$gene_id, , drop = FALSE]
  #   bx <- data.frame(
  #     gene    = rep(top$gene_name, times = ncol(nc)),
  #     pattern = rep(top$pattern, times = ncol(nc)),
  #     sample  = rep(colnames(nc), each = nrow(nc)),
  #     count   = as.vector(nc)
  #   )
  #   bx$group <- factor(cd$group[match(bx$sample, cd$sample)], levels = groups)
  #   bx$panel <- factor(paste0(bx$gene, "\n", bx$pattern), levels = unique(paste0(top$gene_name, "\n", top$pattern)))
  #   p_bx <- ggplot(bx, aes(group, count, color = group)) +
  #     geom_boxplot(outlier.shape = NA, color = "grey60") +
  #     geom_point(size = 2.5) +
  #     facet_wrap(~ panel, scales = "free_y", ncol = 4) +
  #     scale_color_manual(values = group_colors, guide = "none") +
  #     scale_x_discrete(labels = c("WT", "KO", "KO EE")) +
  #     labs(title = paste0("Top genes per pattern (", tissue, ")"), x = NULL, y = "Normalized counts") +
  #     theme_bw() + theme(strip.text = element_text(size = 8))
  #   ggsave(file.path(out_dir, "top_genes_boxplots.png"), p_bx, width = 11, height = 10)
  # }

  # cat("Results and plots in:", out_dir, "\n")
}
