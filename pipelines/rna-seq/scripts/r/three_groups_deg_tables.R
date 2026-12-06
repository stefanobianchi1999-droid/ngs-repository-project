# ============================================
# Exercise_GF: tabelle complete dei DEG in Excel (una cartella di lavoro)
#   - README con la spiegazione delle colonne
#   - un foglio per tessuto x confronto: TUTTI i geni testati con le statistiche
#     DESeq2, ordinati per padj, con una colonna che segnala i DEG (padj < 0.05)
#   - un foglio per tessuto con tutti i confronti, il test LRT e il pattern
# Legge le tabelle create da three_groups_exercise_gf.R (non rilancia DESeq2).
# Output: results/rna-seq/Exercise_GF/deliverables/Bex3KO_DEG_tables.xlsx
#
# Da lanciare con la working directory nella root del progetto:
#   setwd("C:/Users/hp/Documents/GitHub/ngs-repository-project")
#   source("pipelines/rna-seq/scripts/r/three_groups_deg_tables.R")
# ============================================
library(openxlsx)
source("pipelines/rna-seq/scripts/r/workbook_properties.R")

deg_tables_creator <- function(input_file, out_dir, tissue, padj_cut){

  wb <- createWorkbook()

  addWorksheet(wb, "README")
  writeData(wb, "README", readme, headerStyle = header_style)
  setColWidths(wb, "README", cols = 1:2, widths = c(32, 120))

  # ---------- Un foglio per tessuto x confronto ----------
  summary_rows <- list()


    tab <- read.csv(input_file, check.names = FALSE)
    contrast_names <- sub("^log2FC_", "", grep("^log2FC_", names(tab), value = TRUE))

    for (i in seq_along(contrast_names)) {
      s <- contrast_names[i]
      d <- data.frame(
        gene_id        = tab$gene_id,
        gene_name      = tab$gene_name,
        chromosome     = tab$chrom,
        baseMean       = tab$baseMean,
        log2FoldChange = tab[[paste0("log2FC_", s)]],
        lfcSE          = tab[[paste0("lfcSE_", s)]],
        stat           = tab[[paste0("stat_", s)]],
        pvalue         = tab[[paste0("pvalue_", s)]],
        padj           = tab[[paste0("padj_", s)]]
      )
      d$DEG <- !is.na(d$padj) & d$padj < padj_cut
      d$direction <- ifelse(d$DEG, ifelse(d$log2FoldChange > 0, "Up", "Down"), "")
      d <- d[order(d$padj, na.last = TRUE), ]

      sheet <- paste0(tissue, "_", contrast_names[i])
      addWorksheet(wb, sheet)
      writeData(wb, sheet, paste0(tissue, ": ", contrast_names[i],
                                  " (log2FC > 0 = higher in ", sub("_vs_.*", "", contrast_names[i]),
                                  "); DEGs: padj < ", padj_cut,", highlighted"), startRow = 1)
      writeData(wb, sheet, d, startRow = 2, headerStyle = header_style)

      n_deg <- sum(d$DEG)
      if (n_deg > 0) addStyle(wb, sheet, sig_style, rows = 2 + seq_len(n_deg), cols = 1:ncol(d),
                              gridExpand = TRUE)
      addStyle(wb, sheet, createStyle(numFmt = "0.00"), rows = 3:(nrow(d) + 2), cols = 4:7,
              gridExpand = TRUE, stack = TRUE)
      addStyle(wb, sheet, createStyle(numFmt = "0.00E+00"), rows = 3:(nrow(d) + 2), cols = 8:9,
              gridExpand = TRUE, stack = TRUE)
      freezePane(wb, sheet, firstActiveRow = 3, firstActiveCol = 3)
      addFilter(wb, sheet, rows = 2, cols = 1:ncol(d))
      setColWidths(wb, sheet, cols = 1:ncol(d), widths = c(22, 16, 11, 11, 15, 9, 9, 11, 11, 8, 10))

      summary_rows[[length(summary_rows) + 1]] <- data.frame(
        Tissue = tissue, Comparison = contrast_names[i], Sheet = sheet,
        Genes_tested = sum(!is.na(d$padj)), DEGs = n_deg,
        Up = sum(d$direction == "Up"), Down = sum(d$direction == "Down"))
    }

    # ---------- Foglio con tutti i confronti + LRT + pattern ----------
    all <- tab
    names(all)[names(all) == "chrom"] <- "chromosome"
    sheet <- paste0(tissue, "_all_comparisons")
    addWorksheet(wb, sheet)
    writeData(wb, sheet, all, headerStyle = header_style)
    freezePane(wb, sheet, firstActiveRow = 2, firstActiveCol = 3)
    addFilter(wb, sheet, rows = 1, cols = 1:ncol(all))
    setColWidths(wb, sheet, cols = 1:ncol(all), widths = "auto")
  

  # ---------- Riepilogo dei numeri, subito dopo il README ----------
  summ <- do.call(rbind, summary_rows)
  addWorksheet(wb, "Summary")
  writeData(wb, "Summary", summ, headerStyle = header_style)
  setColWidths(wb, "Summary", cols = 1:ncol(summ), widths = c(14, 26, 18, 14, 8, 8, 8))
  worksheetOrder(wb) <- c(1, length(names(wb)), 2:(length(names(wb)) - 1))

  out_file <- file.path(out_dir, "DEG_tables.xlsx")
  saveWorkbook(wb, out_file, overwrite = TRUE)
  print(summ, row.names = FALSE)
  cat("Saved:", out_file, "\n")
}
