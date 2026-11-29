pattern_levels <- c("KO altered, rescued by EE", "KO altered, partially rescued",
                    "KO altered, EE intermediate", "KO altered, not rescued",
                    "EE-specific", "KO vs EE only (WT in between)",
                    "EE vs WT only (KO in between)", "LRT only", "Other")

classify_pattern <- function(ko, ee_wt, ee_ko, tab, names) {
  sig <- function(x) !is.na(x$padj) & x$padj < padj_cut
  s_ko <- sig(ko) #knock out - gene silenziato
  s_eewt <- sig(ee_wt) #wild tipe
  s_eeko <- sig(ee_ko) #knock out ma enriched

  d_ko <- sign(ko$log2FoldChange)
  d_eewt <- sign(ee_wt$log2FoldChange)
  d_eeko <- sign(ee_ko$log2FoldChange)

  p <- rep("Other", length(s_ko))
  # alterato nel KO, l'EE lo riporta verso il WT
  p[s_ko & s_eeko & !s_eewt & d_eeko == -d_ko ] <- "KO altered, rescued by EE"
  p[s_ko & s_eeko & d_eeko == -d_ko & s_eewt & d_eewt == d_ko] <- "KO altered, partially rescued"
  # alterato nel KO, l'EE non lo corregge
  p[s_ko & !s_eeko & s_eewt & d_eewt == d_ko] <- "KO altered, not rescued"
  # alterato nel KO, l'EE sta a meta' (nessun contrasto con l'EE significativo)
  p[s_ko & !s_eeko & !s_eewt] <- "KO altered, EE intermediate"
  # non alterato nel KO, cambiato solo dall'EE
  p[!s_ko & s_eeko & s_eewt & d_eeko == d_eewt] <- "EE-specific"
  # KO ed EE si discostano dal WT in direzioni opposte, nessuno dei due in modo significativo:
  # differiscono solo tra loro, il WT sta in mezzo
  p[!s_ko & s_eeko & !s_eewt] <- "KO vs EE only (WT in between)"
  # solo l'EE differisce dal WT, il KO sta in mezzo
  p[!s_ko & !s_eeko & s_eewt] <- "EE vs WT only (KO in between)"
  # LRT significativo ma nessun confronto a coppie lo e'
  p[!s_ko & !s_eeko & !s_eewt] <- "LRT only"
  p
}