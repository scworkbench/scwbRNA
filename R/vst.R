# Fit once over the candidate universe. Per-chunk fits change the LOESS trend.
.rna_vst <- function(reader, all_features, features, cells, chunk_size) {
  .rna_assert(length(cells) >= 2L, "VST requires at least two cells")
  blocks <- lapply(scworkbench::wb_partition_axis(all_features, chunk_size), function(ids) {
    x <- reader(features = ids, cells = cells)$values
    use <- ids %in% features
    if (!any(use)) return(NULL)
    x <- x[use, , drop = FALSE]
    if (!inherits(x, "dgCMatrix")) x <- methods::as(Matrix::Matrix(x, sparse = TRUE) * 1.0, "generalMatrix")
    x <- methods::as(x, "CsparseMatrix")
    .rna_assert(all(is.finite(x@x)) && all(x@x >= 0) && all(x@x == floor(x@x)),
      "VST requires finite nonnegative integer counts")
    x
  })
  phase <- function(label) signalCondition(structure(
    list(message = label, call = NULL, phase = label, source = "vst",
         completed = as.character(length(features)), total = NULL, unit = "candidate features"),
    class = c("scwb_progress_units", "condition")))
  phase("VST assembling")
  counts <- do.call(rbind, unname(Filter(Negate(is.null), blocks)))
  rm(blocks)
  .rna_assert(nrow(counts) == length(features) && ncol(counts) == length(cells),
    "Unexpected VST input dimensions")
  # Assay construction may rewrite underscores and pipes in feature names.
  # Use a private positional axis and map back only after checking both axes.
  dimnames(counts) <- list(paste0("f", seq_len(nrow(counts))), paste0("c", seq_len(ncol(counts))))
  assay <- SeuratObject::CreateAssay5Object(counts = counts)
  phase("VST fitting")
  fit <- Seurat::FindVariableFeatures(assay, selection.method = "vst",
    nfeatures = nrow(counts), verbose = FALSE)
  h <- fit[[]]
  .rna_assert(identical(rownames(h), rownames(counts)) && identical(colnames(fit), colnames(counts)),
    "Seurat changed VST axes")
  score <- h[["vf_vst_counts_variance.standardized"]]
  rank <- h[["vf_vst_counts_rank"]]
  .rna_assert(length(score) == nrow(counts) && all(is.finite(score)) &&
    identical(sort(as.integer(rank)), seq_len(nrow(counts))),
    "Seurat could not provide finite VST scores and ranks. Check count variability and Seurat version.")
  phase("VST summarizing")
  detected <- as.numeric(Matrix::rowSums(counts > 0))
  data.frame(feature_id = features, mean = h$vf_vst_counts_mean,
    variance = h$vf_vst_counts_variance, score = score, native_rank = as.integer(rank),
    detected_cells = detected, detected_fraction = detected / ncol(counts),
    stringsAsFactors = FALSE)
}

#' Extract selected gene or peak identifiers for downstream operations
#'
#' @param table The selected_features data frame returned by wb$data().
#' @return A character vector of selected feature IDs in increasing rank order.
#' @export
selected_feature_ids <- function(table) {
  .rna_assert(is.data.frame(table) && all(c("feature_id","rank","selected") %in% names(table)) &&
    is.logical(table$selected) && !anyNA(table$selected) && !anyNA(table$feature_id) &&
    !anyDuplicated(table$feature_id) && is.numeric(table$rank) && !anyNA(table$rank) &&
    identical(sort(as.numeric(table$rank)), as.numeric(seq_len(nrow(table)))),
    "Expected a complete ranked feature selection table")
  ix <- which(table$selected)
  as.character(table$feature_id[ix[order(table$rank[ix])]])
}
