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

# ============================================
# Patterns: named sets of signatures.
#
# Manual mode (config patterns$sets not empty): every set has a label and a
# `match` list; each match entry gives the state of some comparisons, e.g.
#   list(Bex3KO_vs_WT_Control = ">", Bex3KO_EE_vs_Bex3KO = "<")
# Comparisons left out match any state. A gene belongs to a pattern when it
# matches at least one entry; a gene can belong to several patterns.
#
# Auto mode (no sets): the most frequent signatures with at least one
# significant comparison become the patterns, one per signature.
# ============================================

PATTERN_SEP <- "; "            # separator in the CSV `pattern` column
STATES <- c(">", "<", "=")

# Comparison names from the CSV columns (log2FC_<comparison>), in column order
comparison_names <- function(tab) {
  sub("^log2FC_", "", grep("^log2FC_", names(tab), value = TRUE))
}

# Gene x comparison matrix of ">", "<", "=" built from the CSV columns:
# works on an existing three_groups_results.csv, without rerunning DESeq2
pair_states_from_tab <- function(tab, padj_cut) {
  cmp <- comparison_names(tab)
  states <- do.call(cbind, lapply(cmp, function(cn) {
    pair_state(list(padj = tab[[paste0("padj_", cn)]],
                    log2FoldChange = tab[[paste0("log2FC_", cn)]]), padj_cut)
  }))
  colnames(states) <- cmp
  states
}

# File-safe id from a label: "KO altered, rescued by EE" -> "ko_altered_rescued_by_ee"
pattern_slug <- function(label) {
  gsub("^_+|_+$", "", gsub("[^a-z0-9]+", "_", tolower(label)))
}

# Stops with a clear message if the config sets are not usable
validate_pattern_sets <- function(sets, comparisons) {
  labels <- vapply(sets, function(s) if (is.null(s$label)) "" else as.character(s$label), character(1))
  if (any(labels == "")) stop("patterns$sets: every set needs a non-empty 'label'")
  if (any(grepl(";", labels, fixed = TRUE)))
    stop("patterns$sets: labels cannot contain ';': ", paste(labels[grepl(";", labels)], collapse = ", "))
  if (anyDuplicated(labels)) stop("patterns$sets: duplicated label '", labels[anyDuplicated(labels)], "'")
  ids <- pattern_slug(labels)
  if (anyDuplicated(ids)) stop("patterns$sets: two labels give the same file id '", ids[anyDuplicated(ids)], "'")

  for (s in sets) {
    if (length(s$match) == 0) stop("patterns$sets: '", s$label, "' has no 'match' entries")
    for (cond in s$match) {
      cn <- names(cond)
      if (length(cond) == 0 || is.null(cn))
        stop("patterns$sets: '", s$label, "' has an empty match entry")
      bad <- setdiff(cn, comparisons)
      if (length(bad) > 0)
        stop("patterns$sets: '", s$label, "' uses unknown comparison(s) ", paste(bad, collapse = ", "),
             ". Valid comparisons: ", paste(comparisons, collapse = ", "))
      ops <- unlist(cond)
      if (!all(ops %in% STATES))
        stop("patterns$sets: '", s$label, "' uses state(s) ", paste(setdiff(ops, STATES), collapse = ", "),
             "; allowed states are \">\", \"<\", \"=\" (quoted in the YAML)")
    }
  }
  invisible(TRUE)
}

# Readable definition of a set: entries joined by " OR ", e.g.
#   "Bex3KO > WT_Control | Bex3KO_EE = WT_Control OR Bex3KO < WT_Control | ..."
pattern_definition <- function(set) {
  entries <- vapply(set$match, function(cond) {
    parts <- mapply(function(cn, op) paste(sub("_vs_.*$", "", cn), op, sub("^.*_vs_", "", cn)),
                    names(cond), unlist(cond))
    paste(parts, collapse = " | ")
  }, character(1))
  paste(entries, collapse = " OR ")
}

# Auto mode: one set per frequent signature (same rule the charts used so far)
auto_pattern_sets <- function(tab, states, lrt_ok, max_n, min_genes) {
  sig <- tab$signature[lrt_ok & grepl("[<>]", tab$signature)]
  n <- sort(table(sig), decreasing = TRUE)
  top <- head(names(n[n >= min_genes]), max_n)
  lapply(top, function(s) {
    row <- states[match(s, tab$signature), ]
    list(label = s, id = signature_id(s), match = list(as.list(row)))
  })
}

# Gene x pattern logical matrix: TRUE if the gene matches at least one entry
# of the pattern. Only LRT-significant genes can belong to a pattern.
pattern_membership <- function(states, sets, lrt_ok) {
  m <- matrix(FALSE, nrow = nrow(states), ncol = length(sets),
              dimnames = list(NULL, vapply(sets, function(s) s$label, character(1))))
  for (j in seq_along(sets)) {
    hit <- Reduce(`|`, lapply(sets[[j]]$match, function(cond) {
      Reduce(`&`, Map(function(cn, op) states[, cn] == op, names(cond), unlist(cond)),
             rep(TRUE, nrow(states)))
    }))
    m[, j] <- hit & lrt_ok
  }
  m
}

# CSV column: labels of all the patterns of a gene, joined by PATTERN_SEP;
# "Other" if LRT-significant but in no pattern
pattern_column <- function(membership, lrt_ok) {
  lab <- rep("", nrow(membership))
  for (j in seq_len(ncol(membership))) {
    hit <- membership[, j]
    lab[hit] <- ifelse(lab[hit] == "", colnames(membership)[j],
                       paste0(lab[hit], PATTERN_SEP, colnames(membership)[j]))
  }
  lab[lab == ""] <- "Other"
  lab[!lrt_ok] <- "Not significant (LRT)"
  lab
}

# Gene ids of a pattern, reading the CSV `pattern` column (genes can be in several)
genes_in_pattern <- function(tab, label) {
  in_it <- vapply(strsplit(tab$pattern, PATTERN_SEP, fixed = TRUE),
                  function(x) label %in% x, logical(1))
  tab$gene_id[in_it]
}

# Entry point used by deseq2_analysis_v2.R: needs tab with LRT_padj, padj_*,
# log2FC_* and signature. cfg = config `patterns` section (may be empty).
# Returns the `pattern` column, the membership matrix and the pattern_sets table.
assign_patterns <- function(tab, padj_cut, cfg) {
  min_genes <- if (is.null(cfg$min_genes)) 5 else cfg$min_genes
  max_n     <- if (is.null(cfg$max_n)) 8 else cfg$max_n
  lrt_ok <- !is.na(tab$LRT_padj) & tab$LRT_padj < padj_cut
  states <- pair_states_from_tab(tab, padj_cut)

  if (length(cfg$sets) > 0) {
    mode <- "manual"
    # `match` written as a single mapping instead of a list of mappings: wrap it
    cfg_sets <- lapply(cfg$sets, function(s) {
      if (!is.null(names(s$match))) s$match <- list(s$match)
      s
    })
    validate_pattern_sets(cfg_sets, colnames(states))
    sets <- lapply(cfg_sets, function(s) list(label = as.character(s$label),
                                              id = pattern_slug(s$label), match = s$match))
  } else {
    mode <- "auto"
    sets <- auto_pattern_sets(tab, states, lrt_ok, max_n, min_genes)
  }

  membership <- pattern_membership(states, sets, lrt_ok)
  n_genes <- colSums(membership)
  table <- data.frame(
    id         = vapply(sets, function(s) s$id, character(1)),
    label      = colnames(membership),
    definition = vapply(sets, pattern_definition, character(1)),
    n_genes    = as.integer(n_genes),
    selected   = n_genes >= min_genes,
    mode       = rep(mode, length(sets))
  )
  list(column = pattern_column(membership, lrt_ok), membership = membership,
       table = table, lrt_ok = lrt_ok, mode = mode, min_genes = min_genes)
}
