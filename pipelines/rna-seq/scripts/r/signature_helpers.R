# ============================================
# Generic signatures (any number of groups).
# Used by deseq2_analysis_v2.R and deseq2_charts.R.
#
# Signature = one relation for each num vs den pair:
#   ">" num higher, "<" num lower, "=" not significant
#   e.g. "Bex3KO > WT_Control | Bex3KO_EE = WT_Control | Bex3KO_EE < Bex3KO"
# ============================================

# State of one comparison (DESeq2 result) for every gene
pair_state <- function(r, padj_cut) {
  s <- !is.na(r$padj) & r$padj < padj_cut
  ifelse(!s, "=", ifelse(r$log2FoldChange > 0, ">", "<"))
}

# Signature of every gene from the comparison results
# res: list of DESeq2 results; comparisons: list of c(num, den), same order
build_signature <- function(res, comparisons, padj_cut) {
  parts <- Map(function(r, cmp) paste0(cmp[1], " ", pair_state(r, padj_cut), " ", cmp[2]),
               res, comparisons)
  do.call(paste, c(unname(parts), sep = " | "))
}

# "Bex3KO > WT_Control | Bex3KO_EE = WT_Control" -> one line per comparison
pretty_signature <- function(s) gsub(" \\| ", "\n", gsub("_", " ", s))

# Short id for file names: one letter per comparison, in signature order
#   ">" -> U (numerator higher), "<" -> D (lower), "=" -> N (not significant)
#   e.g. "Bex3KO > WT_Control | Bex3KO_EE = WT_Control | Bex3KO_EE < Bex3KO" -> "sig_UND"
# Strings that are not signatures (e.g. "Not significant (LRT)") give NA
signature_id <- function(s) {
  code <- c(">" = "U", "<" = "D", "=" = "N")
  vapply(strsplit(s, " | ", fixed = TRUE), function(parts) {
    ops <- regmatches(parts, regexpr(" [<>=] ", parts))
    if (length(ops) != length(parts)) return(NA_character_)
    paste0("sig_", paste(code[trimws(ops)], collapse = ""))
  }, character(1), USE.NAMES = FALSE)
}
