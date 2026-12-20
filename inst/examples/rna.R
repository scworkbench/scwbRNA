# A synthetic feature-by-cell count matrix with two groups.
library(scworkbench)
wb_operation_pack_load("scwbRNA")
set.seed(42)
b <- wb_init_bundle(tempfile())
cells <- paste0("c", 1:60, "-", rep(1:2, each = 30))
genes <- paste0("g", 1:100)
groups <- rep(c("A", "B"), each = 30)
counts <- matrix(rpois(6000, 3), 100, dimnames = list(genes, cells))
counts[1:10, 1:30] <- counts[1:10, 1:30] + 4
wb_define_cells(b, cells, metadata = data.frame(cell_id = cells, group = groups))
wb_attach_matrix(b, "rna", Matrix::Matrix(counts, sparse = TRUE), feature_type = "gene")
run <- function(name, ..., session = wb_session_new()) {
  z <- wb_session_run_op(session, b, paste0("scwbrna::", name),
                         inputs = list(..., min_cells = 1L))
  stopifnot(length(z$run$outputs) > 0L)
  message("OK ", name)
  z
}
ref <- function(z, key) wb_ref_run(z$run$run_id, key)
labels <- run("cell_suffix_label", sep = "-")
qc <- run("rna_qc_metrics", matrix = "rna", mitochondrial_features = genes[1:2])
selection <- run("hvg_select", matrix = "rna", n_features = 20L, method = "vst")
norm <- run("matrix_log_normalize", matrix = "rna", output_matrix_id = "logrna")
scaled <- run("matrix_scale_transform", matrix = "rna", scale_factor = 0.5,
              output_layer = "scaled", output_matrix_id = "half")
stopifnot(length(scwbRNA::selected_feature_ids(selection$run$outputs$selected_features$table)) == 20L)
print(head(selection$run$outputs$selected_features$table))
for (x in list(labels, qc, selection, norm, scaled)) wb_session_discard(x$session)
wb_close_bundle(b)
