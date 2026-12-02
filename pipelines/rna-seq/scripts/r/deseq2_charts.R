library(ggplot2)
library(ggrepel)   # etichette che non si sovrappongono

# ============================================
# Helper generici (qualsiasi numero di gruppi)
# ============================================

# Ordine dei gruppi come in deseq2_analysis_v2.R (reference per primo):
# combn(group_levels, 2) mette il livello i-esimo al numeratore i-1 volte,
# quindi basta contare quante volte ogni gruppo e' numeratore nei contrasti.
group_order_from_contrasts <- function(groups, contrast_names) {
  numerators <- sub("_vs_.*$", "", contrast_names)
  n_num <- vapply(groups, function(g) sum(numerators == g), numeric(1))
  groups[order(n_num)]
}

# Gruppo di ogni campione: i nomi sono "<group>_<tissue>_<rep>" (prep_salmon.R)
sample_groups <- function(sample_names, groups, tissue) {
  vapply(sample_names, function(s) {
    hit <- groups[startsWith(s, paste0(groups, "_", tissue, "_"))]
    if (length(hit) != 1) stop("Impossibile assegnare il campione '", s, "' a un gruppo")
    hit
  }, character(1))
}

# Firme con almeno un confronto significativo, le piu' numerose per prime
top_signatures <- function(lrt_sig, max_signatures, min_genes) {
  sig <- lrt_sig$signature[grepl("[<>]", lrt_sig$signature)]
  n <- sort(table(sig), decreasing = TRUE)
  n <- n[n >= min_genes]
  head(names(n), max_signatures)
}

# "Bex3KO > WT_Control | Bex3KO_EE = WT_Control" -> una riga per confronto
pretty_signature <- function(s) gsub(" \\| ", "\n", gsub("_", " ", s))

# Z-score per gene su log2(conte normalizzate + 1), solo geni con varianza > 0
gene_zscores <- function(norm, gene_ids, samples) {
  mat <- log2(as.matrix(norm[gene_ids, samples, drop = FALSE]) + 1)
  mat <- mat[apply(mat, 1, sd) > 0, , drop = FALSE]
  t(scale(t(mat)))
}


# ============================================
# Barplot dei DEG (su/giu') per ogni confronto
# ============================================
deg_barplot_drawer <- function(tab, contrast_names, padj_cut, tissue, chart_dir) {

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

  ggsave(file.path(chart_dir, "deg_barplot.png"), p, width = 7, height = 5.5)
  write.csv(counts[, c("contrast", "direction", "n")],
            file.path(chart_dir, "deg_counts.csv"), row.names = FALSE)
}


# ============================================
# Volcano plot: uno per confronto + tutti i confronti affiancati
# ============================================
volcano_colors <- c(Up = "firebrick", Down = "steelblue", "Not significant" = "grey75")

# Tabella per il volcano di un confronto (contrast_name es. "Bex3KO_vs_WT_Control")
volcano_data <- function(tab, contrast_name, padj_cut, lfc_max) {
  d <- data.frame(gene_name = tab$gene_name, baseMean = tab$baseMean,
                  log2FoldChange = tab[[paste0("log2FC_", contrast_name)]],
                  padj = tab[[paste0("padj_", contrast_name)]],
                  contrast = gsub("_", " ", contrast_name))
  d <- d[!is.na(d$padj) & !is.na(d$log2FoldChange), ]
  # padj = 0 darebbe -log10 = Inf: lo fisso a 1e-300
  d$padj <- pmax(d$padj, 1e-300)
  # Geni fuori scala: li porto sul bordo dell'asse x e li disegno come triangoli
  d$out_of_range <- abs(d$log2FoldChange) > lfc_max
  d$log2FoldChange <- pmax(pmin(d$log2FoldChange, lfc_max), -lfc_max)
  d$signif <- ifelse(d$padj < padj_cut & d$log2FoldChange > 0, "Up",
              ifelse(d$padj < padj_cut & d$log2FoldChange < 0, "Down", "Not significant"))
  d[order(d$padj), ]
}

# Geni da etichettare: i piu' significativi, ben espressi, non fuori scala,
# esclusi i geni senza nome utile (ID Ensembl, predetti di topo Gm..., ...Rik)
label_genes <- function(d, n) {
  ok <- d$signif != "Not significant" & d$baseMean >= 100 & !d$out_of_range &
        !grepl("^Gm[0-9]|Rik$|^ENS", d$gene_name)
  head(d[ok, ], n)
}

volcano_layers <- function(padj_cut, lfc_max) {
  list(scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17), guide = "none"),
       geom_vline(xintercept = c(-1, 1), linetype = "dotted", color = "grey50"),
       geom_hline(yintercept = -log10(padj_cut), linetype = "dashed"),
       coord_cartesian(xlim = c(-lfc_max, lfc_max)),
       scale_color_manual(values = volcano_colors, breaks = names(volcano_colors)))
}

# Un volcano grande per un confronto: volcano_<confronto>.png
volcano_drawer <- function(tab, contrast_name, padj_cut, tissue, chart_dir,
                           lfc_max = 6, n_labels = 15) {
  d   <- volcano_data(tab, contrast_name, padj_cut, lfc_max)
  lab <- label_genes(d, n_labels)
  label <- gsub("_", " ", contrast_name)

  p <- ggplot(d, aes(log2FoldChange, -log10(padj), color = signif)) +
    geom_point(aes(shape = out_of_range), size = 1.6, alpha = 0.6) +
    volcano_layers(padj_cut, lfc_max) +
    geom_text_repel(data = lab, aes(label = gene_name), size = 4.5, fontface = "bold",
                    box.padding = 0.5, point.padding = 0.3, min.segment.length = 0,
                    max.overlaps = Inf, seed = 1, show.legend = FALSE) +
    annotate("label", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.3, size = 5,
             label = paste0("Up: ", sum(d$signif == "Up"), "   Down: ", sum(d$signif == "Down"))) +
    labs(title = paste0(label, " (", tissue, ")"),
         subtitle = paste0("Colored = padj < ", padj_cut, "; log2FC > 0 = higher in ",
                           sub(" vs .*", "", label), "; top ", n_labels, " significant genes labelled"),
         x = "log2 fold change", y = "-log10 adjusted p-value", color = NULL) +
    theme_bw(base_size = 15) +
    theme(plot.title.position = "plot", legend.position = "bottom",
          plot.title = element_text(face = "bold"))

  ggsave(file.path(chart_dir, paste0("volcano_", contrast_name, ".png")), p,
         width = 10, height = 8.5)
}

# Tutti i confronti affiancati (al massimo 3 per riga): volcano_all_contrasts.png
volcano_grid_drawer <- function(tab, contrast_names, padj_cut, tissue, chart_dir,
                                lfc_max = 6, n_labels = 8) {
  volc <- do.call(rbind, lapply(contrast_names, volcano_data, tab = tab,
                                padj_cut = padj_cut, lfc_max = lfc_max))
  levels_ <- gsub("_", " ", contrast_names)
  volc$contrast <- factor(volc$contrast, levels = levels_)
  lab <- do.call(rbind, lapply(split(volc, volc$contrast), label_genes, n = n_labels))
  n_lab <- data.frame(contrast = factor(levels_, levels = levels_),
                      label = vapply(levels_, function(l) {
                        d <- volc[volc$contrast == l, ]
                        paste0("Up: ", sum(d$signif == "Up"), "   Down: ", sum(d$signif == "Down"))
                      }, character(1)))

  n_col <- min(3, length(contrast_names))
  n_row <- ceiling(length(contrast_names) / n_col)

  p <- ggplot(volc, aes(log2FoldChange, -log10(padj), color = signif)) +
    geom_point(aes(shape = out_of_range), size = 1.1, alpha = 0.6) +
    volcano_layers(padj_cut, lfc_max) +
    geom_text_repel(data = lab, aes(label = gene_name), size = 3.8, fontface = "bold",
                    box.padding = 0.4, min.segment.length = 0, max.overlaps = Inf,
                    seed = 1, show.legend = FALSE) +
    geom_text(data = n_lab, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE,
              hjust = -0.05, vjust = 1.6, size = 4.2) +
    facet_wrap(~ contrast, ncol = n_col) +
    labs(title = paste0("Volcano plots: ", tissue),
         subtitle = paste0("Colored = padj < ", padj_cut,
                           "; log2FC > 0 = higher in the first group of each comparison; ",
                           "triangles = |log2FC| > ", lfc_max, " (drawn at the edge)"),
         x = "log2 fold change", y = "-log10 adjusted p-value", color = NULL) +
    theme_bw(base_size = 14) +
    theme(plot.title.position = "plot", legend.position = "bottom",
          strip.text = element_text(size = 13, face = "bold"))

  ggsave(file.path(chart_dir, "volcano_all_contrasts.png"), p,
         width = 6 * n_col, height = 1.5 + 6 * n_row)
}


# ============================================
# Heatmap dei geni LRT, raggruppati per firma
# ============================================
signature_heatmap_drawer <- function(z, sig_genes, sig_levels, sample_group, groups,
                                     order_lfc, tissue, chart_dir) {
  sig_genes <- sig_genes[sig_genes$gene_id %in% rownames(z), ]
  if (nrow(sig_genes) == 0) return(invisible(NULL))

  ord_samples <- names(sample_group)[order(factor(sample_group, levels = groups))]
  # Dentro ogni firma: dal log2FC piu' alto al piu' basso del primo contrasto
  ord_genes <- sig_genes$gene_id[order(factor(sig_genes$signature, levels = sig_levels),
                                       -sig_genes[[order_lfc]])]

  hm <- data.frame(
    gene      = rep(ord_genes, times = length(ord_samples)),
    sample    = rep(ord_samples, each = length(ord_genes)),
    z         = as.vector(z[ord_genes, ord_samples]),
    signature = rep(sig_genes$signature[match(ord_genes, sig_genes$gene_id)],
                    times = length(ord_samples))
  )
  hm$gene      <- factor(hm$gene, levels = rev(ord_genes))
  hm$sample    <- factor(gsub("_", " ", hm$sample), levels = gsub("_", " ", ord_samples))
  hm$signature <- factor(pretty_signature(hm$signature), levels = pretty_signature(sig_levels))
  hm$z <- pmax(pmin(hm$z, 2), -2)

  p <- ggplot(hm, aes(sample, gene, fill = z)) +
    geom_tile() +
    facet_grid(signature ~ ., scales = "free_y", space = "free_y") +
    scale_fill_gradient2(low = "steelblue", mid = "white", high = "firebrick", name = "z-score") +
    labs(title = paste0("Genes changing among groups, by signature (", tissue, ")"),
         x = NULL, y = NULL) +
    theme_minimal() +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1),
          strip.text.y = element_text(angle = 0, hjust = 0, size = 7),
          panel.grid = element_blank())

  ggsave(file.path(chart_dir, "heatmap_signatures.png"), p,
         width = 10, height = max(6, 1.2 * length(sig_levels) + 2), bg = "white")
}


# ============================================
# Andamento medio di ogni firma (z-score medio per gruppo)
# ============================================
signature_profiles_drawer <- function(z, sig_genes, sig_levels, sample_group, groups,
                                      group_colors, tissue, chart_dir) {
  sig_genes <- sig_genes[sig_genes$gene_id %in% rownames(z), ]
  if (nrow(sig_genes) == 0) return(invisible(NULL))
  z <- z[sig_genes$gene_id, , drop = FALSE]

  zm <- sapply(groups, function(g) rowMeans(z[, names(sample_group)[sample_group == g], drop = FALSE]))
  zm <- matrix(zm, ncol = length(groups), dimnames = list(rownames(z), groups))

  traj <- data.frame(
    gene      = rep(rownames(zm), times = length(groups)),
    group     = factor(rep(groups, each = nrow(zm)), levels = groups),
    z         = as.vector(zm),
    signature = factor(rep(pretty_signature(sig_genes$signature), times = length(groups)),
                       levels = pretty_signature(sig_levels))
  )
  n_lab <- data.frame(signature = factor(pretty_signature(sig_levels),
                                         levels = pretty_signature(sig_levels)),
                      label = paste0("n = ", as.vector(table(factor(sig_genes$signature,
                                                                    levels = sig_levels)))))

  p <- ggplot(traj, aes(group, z, group = gene)) +
    geom_line(alpha = 0.08, color = "grey40") +
    stat_summary(aes(group = 1), fun = mean, geom = "line", linewidth = 1.3, color = "black") +
    stat_summary(aes(group = 1, color = group), fun = mean, geom = "point", size = 3) +
    geom_text(data = n_lab, aes(x = (length(groups) + 1) / 2, y = 2.3, label = label),
              inherit.aes = FALSE, size = 3) +
    facet_wrap(~ signature, ncol = 4) +
    scale_color_manual(values = group_colors, guide = "none") +
    scale_x_discrete(labels = gsub("_", " ", groups)) +
    coord_cartesian(ylim = c(-2.5, 2.5)) +
    labs(title = paste0("Expression patterns across groups (", tissue, ")"),
         x = NULL, y = "Mean z-score (log2 normalized counts)") +
    theme_bw() +
    theme(strip.text = element_text(size = 7),
          axis.text.x = element_text(angle = 20, hjust = 1))

  n_rows <- ceiling(length(sig_levels) / 4)
  ggsave(file.path(chart_dir, "signature_profiles.png"), p,
         width = 14, height = 1 + 3.5 * n_rows)
}


# ============================================
# Boxplot dei geni piu' significativi (LRT) per ogni firma
# ============================================
top_genes_boxplot_drawer <- function(norm, sig_genes, sig_levels, sample_group, groups,
                                     group_colors, tissue, chart_dir, n_per_signature = 4) {
  # tab e' gia' ordinata per LRT_padj: head() prende i piu' significativi
  top <- do.call(rbind, lapply(sig_levels, function(s)
    head(sig_genes[sig_genes$signature == s, ], n_per_signature)))
  if (is.null(top) || nrow(top) == 0) return(invisible(NULL))

  samples <- names(sample_group)
  nc <- as.matrix(norm[top$gene_id, samples, drop = FALSE])
  bx <- data.frame(
    gene      = rep(top$gene_name, times = ncol(nc)),
    signature = rep(top$signature, times = ncol(nc)),
    sample    = rep(colnames(nc), each = nrow(nc)),
    count     = as.vector(nc)
  )
  bx$group <- factor(sample_group[bx$sample], levels = groups)
  panels <- paste0(top$gene_name, "\n", pretty_signature(top$signature))
  bx$panel <- factor(paste0(bx$gene, "\n", pretty_signature(bx$signature)), levels = unique(panels))

  p <- ggplot(bx, aes(group, count, color = group)) +
    geom_boxplot(outlier.shape = NA, color = "grey60") +
    geom_point(size = 2.5) +
    facet_wrap(~ panel, scales = "free_y", ncol = n_per_signature) +
    scale_color_manual(values = group_colors, guide = "none") +
    scale_x_discrete(labels = gsub("_", " ", groups)) +
    labs(title = paste0("Top genes per signature (", tissue, ")"),
         x = NULL, y = "Normalized counts") +
    theme_bw() +
    theme(strip.text = element_text(size = 7),
          axis.text.x = element_text(angle = 20, hjust = 1))

  n_rows <- ceiling(length(unique(panels)) / n_per_signature)
  ggsave(file.path(chart_dir, "top_genes_boxplots.png"), p,
         width = 3 * n_per_signature, height = 1 + 3 * n_rows)
}


# ============================================
# Drawer: legge i risultati di un tessuto e disegna tutti i grafici
# ============================================
deseq2_charts_drawer <- function(input_file, out_dir, groups, tissue, padj_cut,
                                 max_signatures = 8, min_genes = 5) {

  chart_dir <- file.path(out_dir, paste0("charts_", tissue))
  dir.create(chart_dir, showWarnings = FALSE, recursive = TRUE)

  tab <- read.csv(input_file, check.names = FALSE)
  contrast_names <- sub("^log2FC_", "", grep("^log2FC_", names(tab), value = TRUE))
  groups <- group_order_from_contrasts(groups, contrast_names)
  group_colors <- setNames(hcl.colors(length(groups), "Dark 3"), groups)

  # Il diagramma di Venn si crea (per ora) con three_groups_venn.R

  # ---------- Barplot dei DEG ----------
  deg_barplot_drawer(tab = tab, contrast_names = contrast_names, padj_cut = padj_cut,
                     tissue = tissue, chart_dir = chart_dir)

  # ---------- Volcano plot ----------
  for (cn in contrast_names) {
    volcano_drawer(tab = tab, contrast_name = cn, padj_cut = padj_cut,
                   tissue = tissue, chart_dir = chart_dir)
  }
  volcano_grid_drawer(tab = tab, contrast_names = contrast_names, padj_cut = padj_cut,
                      tissue = tissue, chart_dir = chart_dir)

  # ---------- Grafici per firma: servono le conte normalizzate ----------
  # deseq2_analysis_v2.R le scrive accanto a three_groups_results.csv
  norm_file <- file.path(dirname(input_file), "normalized_counts.csv")
  if (!file.exists(norm_file)) {
    warning("normalized_counts.csv non trovato in ", dirname(input_file),
            ": salto heatmap, profili e boxplot")
    return(invisible(NULL))
  }
  norm <- read.csv(norm_file, row.names = 1, check.names = FALSE)
  samples <- setdiff(names(norm), "gene_name")
  sample_group <- sample_groups(samples, groups, tissue)

  lrt_sig <- tab[!is.na(tab$LRT_padj) & tab$LRT_padj < padj_cut, ]
  sig_levels <- top_signatures(lrt_sig, max_signatures, min_genes)
  if (length(sig_levels) == 0) {
    message("Nessuna firma con almeno ", min_genes, " geni (", tissue, ")")
    return(invisible(NULL))
  }
  sig_genes <- lrt_sig[lrt_sig$signature %in% sig_levels, ]
  z <- gene_zscores(norm, sig_genes$gene_id, samples)

  signature_heatmap_drawer(z = z, sig_genes = sig_genes, sig_levels = sig_levels,
                           sample_group = sample_group, groups = groups,
                           order_lfc = paste0("log2FC_", contrast_names[1]),
                           tissue = tissue, chart_dir = chart_dir)

  signature_profiles_drawer(z = z, sig_genes = sig_genes, sig_levels = sig_levels,
                            sample_group = sample_group, groups = groups,
                            group_colors = group_colors, tissue = tissue,
                            chart_dir = chart_dir)

  top_genes_boxplot_drawer(norm = norm, sig_genes = sig_genes, sig_levels = sig_levels,
                           sample_group = sample_group, groups = groups,
                           group_colors = group_colors, tissue = tissue,
                           chart_dir = chart_dir)

  cat("Plots in:", chart_dir, "\n")
}

deseq2_charts_drawer(input_file = snakemake@input[["input_file"]],
                     out_dir    = snakemake@params[["output_dir"]],
                     groups     = snakemake@params[["groups"]],
                     tissue     = snakemake@wildcards[["tissue"]],
                     padj_cut   = snakemake@params[["padj_cut"]])
