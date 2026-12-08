#!/usr/bin/env Rscript
# Runs the real (unpermuted) SCION network and saves everything a downstream
# permutation shard needs: the processed target/regulator matrices, the fixed
# cluster assignment, and the exact params used (so permutations stay
# consistent with the real network -- see compute_fdr_threshold()).
#
# target/reg matrices are always read as GCT here and re-derived into plain
# TSVs via scion_prepare_gct.R first (see that file for why: PTM omes need
# their row names rebuilt from rdesc metadata, not used as raw GCT row IDs),
# then fed to SCION as format = "delimited".

suppressMessages({
  library(optparse)
  library(SCION)
})
# fixed deployment path (see panoply_scion.wdl) -- matches how this script
# itself is always invoked, rather than a fragile self-locating dirname trick
source("/prot/proteomics/Projects/PGDAC/src/scion_prepare_gct.R")
source("/prot/proteomics/Projects/PGDAC/src/panoply_params.R")

option_list <- list(
  make_option("--target_data_file", type = "character"),
  make_option("--reg_data_file", type = "character"),
  make_option("--ome", type = "character"),
  make_option("--gene_id_col", type = "character"),
  make_option("--ptm_type", type = "character"),
  make_option("--target_genes_file", type = "character", default = NULL),
  make_option("--reg_genes_file", type = "character", default = NULL),
  make_option("--gene_list_header", type = "logical", default = TRUE),
  make_option("--clustering_data_file", type = "character", default = NULL),
  make_option("--clustering_method", type = "character"),
  make_option("--clustering_threshold", type = "double"),
  make_option("--clusters_file", type = "character", default = NULL),
  make_option("--connect_hubs", type = "logical"),
  make_option("--weightthreshold", type = "double"),
  make_option("--normalize", type = "logical"),
  make_option("--num_cores", type = "integer", default = 1),
  make_option("--ptm_sep", type = "character"),
  make_option("--seed", type = "integer"),
  make_option("--nb_trees", type = "integer"),
  make_option("--n_permutations", type = "integer",
              help = "not used by this script; resolved here (command line > yaml) and written to n_permutations.txt so the WDL can size the permutation scatter"),
  make_option("--yaml", type = "character", dest = "yaml_file",
              help = "master-parameters.yaml; its panoply_scion section supplies every parameter not given on the command line"),
  make_option("--out_dir", type = "character", default = ".")
)
opt <- parse_args(OptionParser(option_list = option_list))
opt <- panoply_resolve_params(
  opt, option_list, section = "panoply_scion",
  params = c("gene_id_col", "ptm_type", "clustering_method", "clustering_threshold",
             "connect_hubs", "weightthreshold", "normalize", "ptm_sep", "seed", "nb_trees",
             "n_permutations"),
  # --weightthreshold predates the yaml's snake_case key
  yaml_keys = c(weightthreshold = "weight_threshold"),
  # gene_id_col is a global PANOPLY parameter (the notebook can override it for the whole
  # run); NULL in the panoply_scion section means "use the global one"
  global_keys = c(gene_id_col = "global_parameters$gene_mapping$gene_id_col")
)
if (opt$n_permutations < 1) stop("n_permutations must be at least 1 (got ", opt$n_permutations, ").")

dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)
writeLines(as.character(opt$n_permutations), file.path(opt$out_dir, "n_permutations.txt"))

# bundled in the Docker image (see Dockerfile's `COPY src ...`) as a
# generic default TF/regulator list; --reg_genes_file overrides it.
if (is.null(opt$reg_genes_file)) {
  opt$reg_genes_file <- "/prot/proteomics/Projects/PGDAC/src/TF_names_v_1.01.txt"
  opt$gene_list_header <- FALSE
}

# phosphoproteome/acetylome/ubiquitylome regulator matrices need their PTM
# site reconstructed from rdesc metadata; a plain proteome regulator matrix
# still gets its row names re-derived from gene_id_col (not assumed to
# already equal the raw GCT row ID), just without any site-splitting.
is_ptm <- opt$ome %in% c("phosphoproteome", "acetylome", "ubiquitylome")

target_mat <- prepare_scion_matrix(opt$target_data_file, role = "target")
reg_mat <- prepare_scion_matrix(opt$reg_data_file, role = "reg", gene_id_col = opt$gene_id_col,
                                 is_ptm = is_ptm, ptm_type = opt$ptm_type, ptm_sep = opt$ptm_sep)

# For PTM omes, reg_mat's row names are "<gene><ptm_sep><site>" composite
# strings, but PANOPLY's TF_file lists plain gene symbols (one per omics-wide
# TF, not one per site) -- it has no way to know sites in advance. SCION's
# own reg_genes_file filtering matches against the FULL row name, so a
# plain-gene-symbol list would never match a PTM row name. Filter here
# instead, against just the gene portion, and don't pass reg_genes_file on
# to run_scion() for the PTM case.
reg_genes_file_for_run_scion <- opt$reg_genes_file
if (is_ptm && !is.null(opt$reg_genes_file)) {
  reg_genes <- if (isTRUE(opt$gene_list_header)) {
    utils::read.delim(opt$reg_genes_file, header = TRUE)[[1]]
  } else {
    readLines(opt$reg_genes_file)
  }
  reg_gene_part <- vapply(strsplit(rownames(reg_mat), opt$ptm_sep, fixed = TRUE), `[`, character(1), 1)
  reg_mat <- reg_mat[reg_gene_part %in% reg_genes, , drop = FALSE]
  reg_genes_file_for_run_scion <- NULL
}

# SCION pairs samples by column position, not ID -- see align_scion_samples().
aligned <- align_scion_samples(target_mat, reg_mat)
target_mat <- aligned$target
reg_mat <- aligned$reg

target_tsv <- file.path(opt$out_dir, "target_prepared.tsv")
reg_tsv <- file.path(opt$out_dir, "reg_prepared.tsv")
utils::write.table(target_mat, target_tsv, sep = "\t", col.names = NA, quote = FALSE)
utils::write.table(reg_mat, reg_tsv, sep = "\t", col.names = NA, quote = FALSE)

result <- run_scion(
  target_data_file = target_tsv,
  reg_data_file = reg_tsv,
  target_genes_file = opt$target_genes_file,
  reg_genes_file = reg_genes_file_for_run_scion,
  gene_list_header = opt$gene_list_header,
  clustering_data_file = opt$clustering_data_file,
  format = "delimited",
  clustering_method = opt$clustering_method,
  clustering_threshold = opt$clustering_threshold,
  clusters_file = opt$clusters_file,
  connect_hubs = opt$connect_hubs,
  weightthreshold = opt$weightthreshold,
  normalize = opt$normalize,
  num.cores = opt$num_cores,
  ptm_sep = opt$ptm_sep,
  seed = opt$seed,
  permute = FALSE,
  nb.trees = opt$nb_trees
)

write_scion_network(result$network, file.path(opt$out_dir, "network.tsv"))
saveRDS(result$network, file.path(opt$out_dir, "network.rds"))
saveRDS(result$target, file.path(opt$out_dir, "target.rds"))
saveRDS(result$reg, file.path(opt$out_dir, "reg.rds"))
saveRDS(result$cluster_assignment, file.path(opt$out_dir, "cluster_assignment.rds"))
saveRDS(c(result$params, list(nb.trees = opt$nb_trees)), file.path(opt$out_dir, "params.rds"))

cat("Done. Real network:", nrow(result$network), "edges.\n")
