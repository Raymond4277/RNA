#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  if (!requireNamespace("optparse", quietly = TRUE)) install.packages("optparse", repos = "https://cloud.r-project.org")
  library(optparse)
})

install_if_missing <- function(pkg, bioc = FALSE) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (bioc) {
      if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", repos = "https://cloud.r-project.org")
      BiocManager::install(pkg, ask = FALSE, update = FALSE)
    } else {
      install.packages(pkg, repos = "https://cloud.r-project.org")
    }
  }
}

for (p in c("hdf5r", "Matrix", "Seurat", "data.table", "dplyr")) install_if_missing(p)
for (p in c("SingleCellExperiment", "zellkonverter", "biomaRt", "S4Vectors")) install_if_missing(p, bioc = TRUE)

suppressPackageStartupMessages({
  library(hdf5r)
  library(Matrix)
  library(Seurat)
  library(data.table)
  library(dplyr)
  library(SingleCellExperiment)
  library(zellkonverter)
  library(biomaRt)
  library(S4Vectors)
})

option_list <- list(
  make_option("--repo-dir", type = "character", default = "amp_phase1_ra_viewer/data",
              help = "Directory containing AMP1 data files."),
  make_option("--h5-file", type = "character", default = "amp-phase1-ra-single-cells-matrix_5265.h5",
              help = "H5 counts filename."),
  make_option("--meta-file", type = "character", default = "amp-phase1-ra-single-cells-meta.rds",
              help = "RDS metadata filename."),
  make_option("--dim-file", type = "character", default = "amp-phase1-ra-single-cells-dimnames_5265.rda",
              help = "RDA dimnames filename."),
  make_option("--out-prefix", type = "character", default = "amp1_tcells",
              help = "Prefix for output files."),
  make_option("--subset-col", type = "character", default = NA,
              help = "Metadata column for subset labels (optional)."),
  make_option("--group-col", type = "character", default = NA,
              help = "Metadata column for disease group labels (optional)."),
  make_option("--donor-col", type = "character", default = NA,
              help = "Metadata column for donor/patient ID (optional)."),
  make_option("--subset-values", type = "character", default = "SC-T1,SC-T2,SC-T3",
              help = "Comma-separated subset values to keep."),
  make_option("--prdm1-gene", type = "character", default = "PRDM1",
              help = "Gene symbol to evaluate."),
  make_option("--skip-ensembl-map", action = "store_true", default = FALSE,
              help = "Skip HGNC->Ensembl conversion and use current rownames as ensembl_id.")
)

opt <- parse_args(OptionParser(option_list = option_list))

h5_file <- file.path(opt$repo_dir, opt$h5_file)
meta_file <- file.path(opt$repo_dir, opt$meta_file)
dim_file <- file.path(opt$repo_dir, opt$dim_file)

stopifnot(file.exists(h5_file), file.exists(meta_file), file.exists(dim_file))

message("[1/8] Inspecting HDF5 structure...")
h5 <- H5File$new(h5_file, mode = "r")
ls_tbl <- h5$ls(recursive = TRUE)
print(ls_tbl)

message("[2/8] Loading metadata and dimnames...")
meta <- readRDS(meta_file)
if (!is.data.frame(meta)) meta <- as.data.frame(meta)

before_objs <- ls()
load(dim_file)
after_objs <- ls()
loaded_objs <- setdiff(after_objs, before_objs)
message("Loaded from dim file: ", paste(loaded_objs, collapse = ", "))

resolve_dim_component <- function(candidates) {
  for (nm in candidates) {
    if (exists(nm, inherits = FALSE)) {
      val <- get(nm, inherits = FALSE)
      if (is.character(val)) return(val)
    }
  }
  NULL
}

gene_names <- resolve_dim_component(c("genes", "gene", "features", "rownames", "dimnames_genes", "gn"))
cell_names <- resolve_dim_component(c("cells", "cell", "barcodes", "colnames", "dimnames_cells", "cn"))

message("[3/8] Loading count matrix...")
read10x_try <- try(Seurat::Read10X_h5(h5_file), silent = TRUE)
if (!inherits(read10x_try, "try-error")) {
  counts <- if (is.list(read10x_try)) read10x_try[[1]] else read10x_try
} else {
  message("Read10X_h5 failed; trying sparse reconstruction from H5 datasets.")

  required <- c("data", "indices", "indptr", "shape")
  paths <- sapply(required, function(k) {
    hit <- ls_tbl %>% dplyr::filter(name == k)
    if (nrow(hit) == 0) return(NA_character_)
    paste0(hit$group[1], ifelse(hit$group[1] == "/", "", "/"), hit$name[1])
  })

  if (any(is.na(paths))) {
    h5$close_all()
    stop("Cannot reconstruct sparse matrix. Missing one of datasets: data/indices/indptr/shape")
  }

  data <- h5[[paths[["data"]]]]$read()
  indices <- h5[[paths[["indices"]]]]$read()
  indptr <- h5[[paths[["indptr"]]]]$read()
  shape <- h5[[paths[["shape"]]]]$read()

  i <- as.integer(indices) + 1L
  p <- as.integer(indptr)
  dims <- as.integer(shape)

  counts <- new("dgCMatrix", x = as.numeric(data), i = i - 1L, p = p, Dim = dims)
}
h5$close_all()

if (is.null(gene_names) || length(gene_names) != nrow(counts)) {
  if (!is.null(rownames(counts))) gene_names <- rownames(counts)
}
if (is.null(cell_names) || length(cell_names) != ncol(counts)) {
  if (!is.null(colnames(counts))) cell_names <- colnames(counts)
}

if (!is.null(gene_names) && length(gene_names) == nrow(counts)) rownames(counts) <- gene_names
if (!is.null(cell_names) && length(cell_names) == ncol(counts)) colnames(counts) <- cell_names

if (is.null(colnames(counts))) {
  stop("Cell names are missing; please inspect dimnames file and update candidate names.")
}

message("Matrix dimension: ", nrow(counts), " genes x ", ncol(counts), " cells")

message("[4/8] Harmonizing metadata with matrix...")
if (!all(colnames(counts) %in% rownames(meta))) {
  if ("cell" %in% names(meta)) rownames(meta) <- meta$cell
  if ("barcode" %in% names(meta)) rownames(meta) <- meta$barcode
}
if (!all(colnames(counts) %in% rownames(meta))) {
  stop("Cannot align metadata rows with matrix columns.")
}
meta <- meta[colnames(counts), , drop = FALSE]

find_col_by_values <- function(df, candidates_regex = NULL, must_contain = NULL) {
  char_cols <- names(df)[sapply(df, function(x) is.character(x) || is.factor(x))]
  for (nm in char_cols) {
    vals <- unique(as.character(df[[nm]]))
    if (!is.null(candidates_regex) && !grepl(candidates_regex, nm, ignore.case = TRUE)) next
    if (!is.null(must_contain) && !all(must_contain %in% vals)) next
    return(nm)
  }
  NULL
}

subset_values <- trimws(strsplit(opt$subset_values, ",")[[1]])
subset_col <- if (!is.na(opt$subset_col)) opt$subset_col else find_col_by_values(meta, must_contain = subset_values)
group_col <- if (!is.na(opt$group_col)) opt$group_col else find_col_by_values(meta, must_contain = c("RA", "OA"))
donor_col <- if (!is.na(opt$donor_col)) opt$donor_col else find_col_by_values(meta, candidates_regex = "donor|patient|subject|individual")

if (is.null(subset_col)) stop("Could not auto-detect subset column. Provide --subset-col.")
if (is.null(group_col)) stop("Could not auto-detect disease group column. Provide --group-col.")
if (is.null(donor_col)) {
  donor_col <- "__donor_missing__"
  meta[[donor_col]] <- "unknown"
}

message("Detected subset column: ", subset_col)
message("Detected group column: ", group_col)
message("Detected donor column: ", donor_col)

message("[5/8] Baseline PRDM1 summary in target subsets...")
if (!(opt$prdm1_gene %in% rownames(counts))) {
  stop("Gene not found in matrix rownames: ", opt$prdm1_gene)
}

keep <- as.character(meta[[subset_col]]) %in% subset_values
counts_sub <- counts[, keep, drop = FALSE]
meta_sub <- meta[keep, , drop = FALSE]
meta_sub$subset <- as.character(meta_sub[[subset_col]])
meta_sub$group <- as.character(meta_sub[[group_col]])
meta_sub$donor <- as.character(meta_sub[[donor_col]])
meta_sub$PRDM1_counts <- as.numeric(counts_sub[opt$prdm1_gene, ])
meta_sub$PRDM1_detected <- meta_sub$PRDM1_counts > 0

cell_table <- table(meta_sub$group, meta_sub$subset)
print(cell_table)

agg_median <- meta_sub %>% group_by(group, subset) %>% summarise(prdm1_median = median(PRDM1_counts), .groups = "drop")
agg_detect <- meta_sub %>% group_by(group, subset) %>% summarise(prdm1_detect_frac = mean(PRDM1_detected), .groups = "drop")
donor_median <- meta_sub %>% group_by(donor, group, subset) %>% summarise(prdm1_median = median(PRDM1_counts), .groups = "drop")

fwrite(as.data.table(agg_median), paste0(opt$out_prefix, "_prdm1_group_subset_median.csv"))
fwrite(as.data.table(agg_detect), paste0(opt$out_prefix, "_prdm1_group_subset_detection.csv"))
fwrite(as.data.table(donor_median), paste0(opt$out_prefix, "_prdm1_donor_group_subset_median.csv"))

message("[6/8] Preparing Geneformer-compatible object...")
if (!opt$skip_ensembl_map) {
  genes <- rownames(counts_sub)
  if (all(grepl("^ENSG", genes))) {
    ensembl_id <- genes
    keep_gene <- rep(TRUE, length(genes))
  } else {
    mart <- useEnsembl("genes", dataset = "hsapiens_gene_ensembl")
    map <- getBM(
      attributes = c("hgnc_symbol", "ensembl_gene_id"),
      filters = "hgnc_symbol",
      values = unique(genes),
      mart = mart
    )
    map <- map[map$hgnc_symbol != "" & map$ensembl_gene_id != "", , drop = FALSE]
    map <- map[!duplicated(map$hgnc_symbol), , drop = FALSE]

    ensembl_id <- map$ensembl_gene_id[match(genes, map$hgnc_symbol)]
    keep_gene <- !is.na(ensembl_id)
  }
} else {
  keep_gene <- rep(TRUE, nrow(counts_sub))
  ensembl_id <- rownames(counts_sub)
}

counts_gf <- counts_sub[keep_gene, , drop = FALSE]
ensembl_id <- ensembl_id[keep_gene]

sce <- SingleCellExperiment(assays = list(counts = counts_gf), colData = DataFrame(meta_sub))
rowData(sce)$ensembl_id <- ensembl_id
colData(sce)$n_counts <- Matrix::colSums(counts_gf)

out_h5ad <- paste0(opt$out_prefix, "_for_geneformer.h5ad")
writeH5AD(sce, out_h5ad, X_name = "counts")

message("[7/8] Writing metadata map and run manifest...")
manifest <- data.frame(
  h5_file = normalizePath(h5_file),
  meta_file = normalizePath(meta_file),
  dim_file = normalizePath(dim_file),
  subset_col = subset_col,
  group_col = group_col,
  donor_col = donor_col,
  n_genes_input = nrow(counts),
  n_cells_input = ncol(counts),
  n_genes_geneformer = nrow(counts_gf),
  n_cells_geneformer = ncol(counts_gf),
  out_h5ad = normalizePath(out_h5ad)
)
fwrite(as.data.table(manifest), paste0(opt$out_prefix, "_manifest.csv"))

message("[8/8] Done.")
message("Outputs:")
message(" - ", paste0(opt$out_prefix, "_prdm1_group_subset_median.csv"))
message(" - ", paste0(opt$out_prefix, "_prdm1_group_subset_detection.csv"))
message(" - ", paste0(opt$out_prefix, "_prdm1_donor_group_subset_median.csv"))
message(" - ", out_h5ad)
message(" - ", paste0(opt$out_prefix, "_manifest.csv"))
