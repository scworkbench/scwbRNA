test_scwbrna_vst <- function() {
  set.seed(4)
  cells <- paste0("cell",1:130)
  features <- paste0("peak",1:300)
  mat <- matrix(rpois(39000, rep(seq(.05,4,length.out=300),130)),
    nrow=300,dimnames=list(features,cells))
  mat[2,] <- mat[1,]
  mat[300,] <- 0
  mat <- Matrix::Matrix(mat,sparse=TRUE)
  chosen <- cells[1:120]
  ref <- SeuratObject::CreateSeuratObject(mat[,chosen], assay="peaks")
  ref <- Seurat::FindVariableFeatures(ref,selection.method="vst",nfeatures=80L,verbose=FALSE)
  truth <- SeuratObject::VariableFeatures(ref[["peaks"]])
  h <- ref[["peaks"]][[]]
  root <- tempfile()
  b <- scworkbench::wb_init_bundle(root)
  on.exit({scworkbench::wb_close_bundle(b);unlink(root,recursive=TRUE)})
  scworkbench::wb_operation_pack_load("scwbRNA")
  scworkbench::wb_define_cells(b,cells)
  scworkbench::wb_set_create(b,"chosen",chosen)
  for(kind in c("peak","gene")) {
    scworkbench::wb_attach_matrix(b,kind,mat,feature_type=kind)
    events <- list()
    z <- withCallingHandlers(
      scworkbench::wb_session_run_op(scworkbench::wb_session_new(),b,"scwbrna::hvg_select",
        inputs=list(matrix=kind,cell_set="set:chosen",n_features=80L,
            chunk_size=if(kind=="gene") 500L else 37L)),
      scwb_progress_units = function(e) {
        if (identical(e$source, "vst")) events[[length(events) + 1L]] <<- e
      })
    stopifnot(identical(vapply(events, function(e) e$phase, ""),
                        c("VST assembling", "VST fitting", "VST summarizing")),
              all(vapply(events, function(e) e$completed, "") == as.character(nrow(mat))))
    tab <- z$run$outputs$selected_features$table
    stopifnot(identical(selected_feature_ids(tab[nrow(tab):1,]),truth),
      identical(tab$score,h[tab$feature_id,"vf_vst_counts_variance.standardized"]),
      identical(tab$rank[tab$selected],as.integer(h[truth,"vf_vst_counts_rank"])),
      identical(tab$score[match(features[1],tab$feature_id)],tab$score[match(features[2],tab$feature_id)]))
    scworkbench::wb_session_discard(z$session)
  }
  TRUE
}

test_scwbrna_hvg_matrix_contract <- function() {
  .rna_activate()
  slot <- scworkbench::wb_op_interface("scwbrna::hvg_select")$inputs$matrix
  stopifnot(identical(slot$matrix_contract$layers, "any"))
  x <- .rna_fixture()
  on.exit({wb_close_bundle(x$bundle); unlink(x$root, recursive = TRUE)})
  values <- as.matrix(wb_slice(x$bundle, "RNA")) / 2 + 0.25
  wb_attach_matrix(x$bundle, "transformed", Matrix::Matrix(values, sparse = TRUE),
    feature_type = "gene", layer = "scaled")
  score <- function(method) wb_operation_pack_sdk_run(x$bundle, "scwbrna::hvg_select",
    list(matrix = "transformed", method = method, n_features = 2L, min_cells = 1L))
  fit <- score("variance")
  stopifnot(fit$ok)
  wb_session_discard(fit$result$session)
  rejected <- score("vst")
  stopifnot(!rejected$ok, rejected$unchanged,
    grepl("VST requires finite nonnegative integer counts", conditionMessage(rejected$error)))
  TRUE
}
