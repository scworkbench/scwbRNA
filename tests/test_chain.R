# Optional cross-pack integration test in the full-stack environment.
check_vst_chain <- function() {
  path <- tempfile("tfidf-trajectory-")
  on.exit(unlink(path, recursive = TRUE))
  ids <- sprintf("c%04d-1", 1:510)
  counts <- Matrix::Matrix(rbind(up = rep(c(0, 6), each = 255),
    down = rep(c(6, 0), each = 255), other = rep(4, 510)), sparse = TRUE)
  set.seed(4)
  background <- matrix(rpois(200*510,seq(.05,1,length.out=200)), nrow=200,
    dimnames=list(paste0("peak",1:200),NULL))
  counts <- rbind(counts,Matrix::Matrix(background,sparse=TRUE))
  colnames(counts) <- ids
  b <- scworkbench::wb_init_bundle(path)
  scworkbench::wb_define_cells(b, ids, metadata = data.frame(
    cell_id = ids, time = floor(seq_along(ids) / 2)))
  scworkbench::wb_attach_matrix(b, "peaks", counts, feature_type = "peak")
  scworkbench::wb_close_bundle(b)

  client <- function() scwbClient::scwb_open(path,
    packs = c("scwbRNA", "scwbATAC", "scwbTrajectory"), progress = FALSE)
  wb <- client()
  pt <- wb$ops$core$metadata_cell_vector(source_column = "time", vector_name = "ptime")
  ptkey <- wb$keep(time = pt$vector)$time$key
  rs <- wb$results()
  hv <- wb$ops$scwbrna$hvg_select(matrix=wb$get(rs$key[rs$id=="peaks"]),
    method="vst", n_features=10L, cell_ids=ids[6:505], chunk_size=50L)
  hk <- wb$keep(selected=hv$selected_features,summary=hv$fit_summary)$selected$key
  fit <- wb$ops$scwbatac$matrix_tfidf(
    matrix = wb$get(rs$key[rs$id == "peaks"]), chunk_size = 100L)
  key <- wb$keep(weighted = fit$matrix, summary = fit$summary)$weighted$key
  wb$close()

  wb <- client()
  features <- scwbRNA::selected_feature_ids(wb$data(wb$get(hk)))
  print(features)
  stopifnot(length(features)==10L)
  ans <- wb$ops$scwbtrajectory$trajectory_single_changepoint_regions(
    matrix = wb$get(key), pseudotime = wb$get(ptkey), features = features,
    cell_ids = rev(ids[6:505]), smooth_window = 200L, window_width = 100L,
    window_jump = 5L, window_min_size = 2L, direction_window = 100L,
    density_smooth_window = 100L, density_scale = 20, change_threshold = 30,
    non_finite_policy = "error", degenerate_bkp_policy = "drop")
  tab <- wb$data(ans$feature_single_changepoints)
  stopifnot(nrow(tab)==10L,setequal(tab$feature_id,features))
  wb$close()
  TRUE
}
if (identical(Sys.getenv("SCWBRNA_TEST_CHAIN"), "1")) check_vst_chain()
