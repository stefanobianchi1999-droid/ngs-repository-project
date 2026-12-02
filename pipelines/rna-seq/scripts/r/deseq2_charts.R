library(ggplot2)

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

  # # Il diagramma di Venn e il barplot dei DEG si creano con three_groups_venn.R e
  # # three_groups_barplot.R, che leggono three_groups_results.csv

  # ---------- Barplot dei DEG ----------
  deg_barplot_drawer(tab = tab, contrast_names = contrast_names, padj_cut = padj_cut,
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
