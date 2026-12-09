source("pipelines/rna-seq/scripts/r/three_groups_deg_tables.R")

deseq2_pathway_analysis <- function(input_file, out_dir, groups, tissue, padj_cut) {
    out_dir_dir <- file.path(out_dir, paste0("tables_", tissue))
    dir.create(out_dir_dir, showWarnings = FALSE, recursive = TRUE)
    deg_tables_creator(input_file = input_file, out_dir = out_dir_dir, tissue = tissue, padj_cut = padj_cut)

}

deseq2_pathway_analysis(input_file = snakemake@input[["input_file"]],
                     out_dir    = snakemake@params[["output_dir"]],
                     groups     = snakemake@params[["groups"]],
                     tissue     = snakemake@wildcards[["tissue"]],
                     padj_cut   = snakemake@params[["padj_cut"]])