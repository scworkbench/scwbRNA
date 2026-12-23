.rna_activate <- function() {
  scworkbench::wb_operation_pack_load("scwbRNA")
}
.rna_fixture <- function() {
  reference <- jsonlite::read_json(file.path(.scwbrna_test_root, "fixtures",
    "old_core_reference.json"), simplifyVector = FALSE)
  root <- tempfile("scwbrna_contract_")
  bundle <- scworkbench::wb_init_bundle(root)
  cells <- as.character(unlist(reference$cells, use.names = FALSE))
  features <- as.character(unlist(reference$features, use.names = FALSE))
  values <- do.call(rbind, lapply(reference$values, function(x)
    as.numeric(unlist(x, use.names = FALSE))))
  dimnames(values) <- list(features, cells)
  scworkbench::wb_define_cells(bundle, cells)
  scworkbench::wb_attach_matrix(bundle, "RNA",
    Matrix::Matrix(values, sparse = TRUE), feature_type = "gene")
  list(root = root, bundle = bundle, reference = reference,
    cells = cells, features = features)
}

.rna_ledger <- function(result) {
  path <- getFromNamespace(".wb_pack_call_path", "scworkbench")(result$session$staging_bundle, result$run$run_id)
  jsonlite::read_json(file.path(path, "invocation.json"))
}
.rna_committed_state <- function(bundle) {
  dag <- scworkbench::wb_prov_bundle_dag(bundle)
  list(scientific_state = scworkbench:::.wb_session_source_identity(
    bundle)$scientific_state_fingerprint,
    artifacts = nrow(scworkbench::wb_art_list(bundle,
      include_history = TRUE)),
    heads = nrow(scworkbench::wb_prov_list_heads(bundle)),
    runs = sum(as.character(dag$nodes$node_type) == "run"))
}

test_scwbrna_scientific_equivalence_contract <- function() {
  .rna_activate(); x <- .rna_fixture()
  on.exit({scworkbench::wb_close_bundle(x$bundle); unlink(x$root, recursive = TRUE, force = TRUE)}, add = TRUE)
  expected <- readRDS(file.path(.scwbrna_test_root, "fixtures/current_scientific_values.rds"))
  inputs <- list(cell_suffix_label = list(sep = "-", mapping = list(A = "sample_a", B = "sample_b"), default_label = "other"),
    rna_qc_metrics = list(matrix = "RNA", mitochondrial_pattern = "^mt-", ribosomal_pattern = "^rpl", chunk_size = 2L),
    hvg_select = list(matrix = "RNA", method = "log_dispersion", n_features = 2L, feature_type = "gene", chunk_size = 2L),
    matrix_log_normalize = list(matrix = "RNA", output_matrix_id = "RNA_log", scale_factor = 1000, chunk_size = 2L),
    matrix_scale_transform = list(matrix = "RNA", output_matrix_id = "RNA_scaled", output_layer = "scaled_counts", scale_factor = 2, chunk_size = 2L))
  # Only the physical format changed for these seven reference tables.
  # Pin both codecs and keep the original column schema, values and metadata.
  tables <- list(cell_suffix_label = "label_table",
    rna_qc_metrics = c("qc_features", "summary"),
    hvg_select = c("selected_features", "fit_summary"),
    matrix_log_normalize = "summary", matrix_scale_transform = "summary")
  for (name in names(tables)) for (out in tables[[name]]) {
    old <- expected[[name]]$outputs[[out]]
    stopifnot(identical(old$table_storage$format, "scworkbench.table.typed-json.v1"))
    old$table_storage$format <- "scworkbench.table.sql.v1"
    old$table_storage$metadata_codec <- "r_v1"
    expected[[name]]$outputs[[out]] <- old
  }
  # Preserve the old cell rows, vector and metadata, adding mapping evidence.
  expected$cell_suffix_label$outputs$label_table$meta$mapping <- list(
    origin = "manual", codebook = inputs$cell_suffix_label$mapping,
    observed = list("A", "B", "Z"), unmapped = list("Z"),
    universe = list(count = 4L, registry_read = "session_cells"))
  # Historical fixture has the old method label. Preserve all numerical expectations.
  for (out in c("selected_features","fit_summary")) {
    old <- expected$hvg_select$outputs[[out]]
    stopifnot(all(old$table$method == "vst"), identical(old$meta$method,"vst"))
    old$table$method[] <- old$meta$method <- "log_dispersion"
    expected$hvg_select$outputs[[out]] <- old
  }
  for (name in names(inputs)) {
    audited <- scworkbench::wb_operation_pack_sdk_run(x$bundle, paste0("scwbrna::", name), c(inputs[[name]], list(min_cells = 1L)))
    if (!audited$ok) stop(audited$error)
    result <- audited$result
    for (out in names(expected[[name]]$outputs)) stopifnot(identical(result$run$outputs[[out]], expected[[name]]$outputs[[out]]))
    if (!is.null(expected[[name]]$matrix_values)) stopifnot(isTRUE(all.equal(
      as.matrix(scworkbench::wb_slice(result$session$staging_bundle, result$run$outputs$matrix$matrix_id)),
      expected[[name]]$matrix_values, tolerance = 1e-14)))
    stopifnot(all(vapply(audited$read_observations, function(read) read$completion == "complete", logical(1))))
    scworkbench::wb_session_discard(result$session)
  }
  TRUE
}
test_scwbrna_conditional_key_and_integer_contract <- function() {
  .rna_activate(); x <- .rna_fixture()
  on.exit({scworkbench::wb_close_bundle(x$bundle); unlink(x$root,
    recursive = TRUE, force = TRUE)}, add = TRUE)
  run <- function(...) {
    result <- scworkbench::wb_session_run_op(
      scworkbench::wb_session_new(), x$bundle, "scwbrna::rna_qc_metrics",
      inputs = c(list(matrix = "RNA", cell_set = "all", min_cells = 1L,
        chunk_size = 2L), list(...)))
    on.exit(scworkbench::wb_session_discard(result$session))
    result$run$outputs$metrics
  }
  stopifnot(identical(unique(run()$key), c("total_counts",
    "detected_features")), identical(unique(run(
      mitochondrial_pattern = "^mt-")$key), c("total_counts",
        "detected_features", "mitochondrial_counts",
        "mitochondrial_percent")), identical(unique(run(
      ribosomal_pattern = "^rpl")$key), c("total_counts",
        "detected_features", "ribosomal_counts", "ribosomal_percent")),
    length(unique(run(mitochondrial_pattern = "^mt-",
      ribosomal_pattern = "^rpl")$key)) == 6L)
  counts <- run(mitochondrial_pattern = "^mt-")
  stopifnot(all(counts$value[counts$key == "mitochondrial_counts"] %% 1 == 0),
    all(is.finite(counts$value)), all(counts$value >= 0))
  TRUE
}

test_scwbrna_hvg_batch_key_rejection_contract <- function() {
  .rna_activate(); x <- .rna_fixture()
  on.exit({try(scworkbench::wb_close_bundle(x$bundle), silent = TRUE);
    unlink(x$root, recursive = TRUE, force = TRUE)}, add = TRUE)
  run <- function(batch_key) scworkbench::wb_session_run_op(
    scworkbench::wb_session_new(), x$bundle, "scwbrna::hvg_select",
    inputs = list(matrix = "RNA", cell_set = "all", min_cells = 1L,
      n_features = 2L, method = "log_dispersion", batch_key = batch_key,
      feature_type = "gene", chunk_size = 2L))

  # Null and omission remain the v3 representations of no batch key (omission
  # is also covered by the full old-core comparator). The generic input
  # boundary rejects empty strings before dispatch, so that old spelling is
  # not representable by the accepted v3 transport.
  null <- run(NULL)
  stopifnot(is.null(null$run$params$batch_key))
  scworkbench::wb_session_discard(null$session)
  before <- .rna_committed_state(x$bundle)
  error <- tryCatch({run("sample"); NULL}, error = identity)
  stopifnot(inherits(error, "error"),
    grepl("batch_key is not supported", conditionMessage(error),
      fixed = TRUE),
    identical(before, .rna_committed_state(x$bundle)))
  TRUE
}

test_scwbrna_rna_qc_failure_contract <- function() {
  .rna_activate(); x <- .rna_fixture()
  on.exit({try(scworkbench::wb_close_bundle(x$bundle), silent = TRUE);
    unlink(x$root, recursive = TRUE, force = TRUE)}, add = TRUE)
  cells <- x$cells[1:2]
  attach <- function(id, values) {
    dimnames(values) <- list(c("g1", "g2"), cells)
    scworkbench::wb_attach_matrix(x$bundle, id,
      Matrix::Matrix(values, sparse = TRUE), feature_type = "gene")
  }
  attach("RNA_fractional", matrix(c(1, 0.5, 0, 2), nrow = 2L))
  attach("RNA_negative", matrix(c(1, -1, 0, 2), nrow = 2L))
  attach("RNA_nonfinite", matrix(c(Inf, 0, 0, 2), nrow = 2L))
  run <- function(matrix_id, ...) scworkbench::wb_session_run_op(
    scworkbench::wb_session_new(), x$bundle, "scwbrna::rna_qc_metrics",
    inputs = c(list(matrix = matrix_id, cell_set = "all", min_cells = 1L,
      chunk_size = 2L), list(...)))
  expect_failure <- function(matrix_id, pattern, ...) {
    before <- .rna_committed_state(x$bundle)
    error <- tryCatch({run(matrix_id, ...); NULL}, error = identity)
    stopifnot(inherits(error, "error"),
      grepl(pattern, conditionMessage(error), fixed = TRUE),
      identical(before, .rna_committed_state(x$bundle)))
    invisible(error)
  }

  expect_failure("RNA_fractional", "matrix contains non-integer values")
  expect_failure("RNA_negative", "matrix contains negative or non-finite values")
  expect_failure("RNA_nonfinite", "finite",
    require_integer_counts = FALSE)
  expect_failure("RNA_fractional",
    "mitochondrial feature ids are absent from the matrix",
    require_integer_counts = FALSE,
    mitochondrial_features = "not_present")

  before_drop <- .rna_committed_state(x$bundle)
  dropped <- run("RNA_fractional", require_integer_counts = FALSE,
    mitochondrial_features = "not_present",
    missing_feature_policy = "drop")
  stopifnot(identical(unique(dropped$run$outputs$metrics$key),
      c("total_counts", "detected_features")),
    nrow(dropped$run$outputs$qc_features$table) == 0L,
    identical(dropped$run$outputs$qc_features$meta$missing_feature_policy,
      "drop"),
    identical(dropped$run$outputs$summary$meta$mitochondrial_missing_features,
      "not_present"))
  scworkbench::wb_session_discard(dropped$session)
  stopifnot(identical(before_drop, .rna_committed_state(x$bundle)))
  TRUE
}

test_scwbrna_promotion_reopen_contract <- function() {
  .rna_activate(); x <- .rna_fixture()
  on.exit({try(scworkbench::wb_close_bundle(x$bundle), silent = TRUE);
    unlink(x$root, recursive = TRUE, force = TRUE)}, add = TRUE)
  suffix <- scworkbench::wb_session_run_op(scworkbench::wb_session_new(),
    x$bundle, "scwbrna::cell_suffix_label", inputs = list(cell_set = "all",
      min_cells = 1L, sep = "-", mapping = list(A = "first"), default_label = "unknown"))
  record <- suffix$run$outputs$label_table$meta$mapping
  stopifnot(identical(record$codebook, list(A = "first")), record$origin == "manual")
  run <- scworkbench::wb_session_run_op(suffix$session,
    x$bundle, "scwbrna::hvg_select", inputs = list(matrix = "RNA",
      cell_set = "all", min_cells = 1L, method = "log_dispersion", n_features = 2L,
      feature_type = "gene", chunk_size = 2L))
  promoted <- scworkbench::wb_session_promote_current(x$bundle, run$session,
    outputs = c("labels", "label_table", "selected_features", "fit_summary"),
    name_prefix = "rna",
    created_by = "scwbrna-test")
  ids <- as.character(promoted$promoted$artifact_id)
  for (value in list(suffix, run)) {
    ledger <- .rna_ledger(value)
    stopifnot(length(ledger$dependencies) == 1L,
      ledger$dependencies[[1L]]$kind %in% c("session_cell_axis", "matrix_feature_annotations"),
      ledger$completion == "complete")
  }
  scworkbench::wb_session_discard(run$session)
  scworkbench::wb_finalize_recipient_bundle(x$bundle)
  scworkbench::wb_close_bundle(x$bundle)
  x$bundle <- scworkbench::wb_open_bundle(x$root, read_only = TRUE)
  retained <- lapply(ids, function(id) scworkbench::wb_art_load(x$bundle, id))
  tables <- Filter(function(x) !is.null(x$meta$mapping), retained)
  stopifnot(length(tables) == 1L, tables[[1]]$meta$mapping$codebook$A == "first",
    identical(unlist(tables[[1]]$meta$mapping$unmapped), c("B", "Z")),
    length(ids) == 4L,
    all(vapply(retained, inherits, logical(1), "wb_primitive")),
    isTRUE(scworkbench::wb_validate_bundle(x$root)))
  TRUE
}

test_scwbrna_activation_rollback_contract <- function() {
  .rna_activate()
  before_ops <- scworkbench::wb_list_ops()
  before_packs <- scworkbench::wb_operation_packs()
  before_identity <- scworkbench::wb_operation_catalog_identity()
  source <- system.file("scworkbench", "operation-pack.json",
    package = "scwbRNA")
  root <- tempfile("scwbrna_bad_manifest_"); dir.create(root)
  on.exit(unlink(root, recursive = TRUE, force = TRUE), add = TRUE)
  manifest <- jsonlite::read_json(source, simplifyVector = FALSE)
  manifest$operations[[1L]]$registry_reads[[1L]]$kind <-
    "key_major_then_cell_v1"
  target <- file.path(root, "operation-pack.json")
  writeChar(jsonlite::toJSON(manifest, auto_unbox = TRUE, null = "null",
    digits = NA), target, eos = NULL, useBytes = TRUE)
  error <- try(scworkbench::wb_operation_pack_activate(target), silent = TRUE)
  stopifnot(inherits(error, "try-error"),
    identical(before_ops, scworkbench::wb_list_ops()),
    identical(before_packs, scworkbench::wb_operation_packs()),
    identical(before_identity, scworkbench::wb_operation_catalog_identity()))
  TRUE
}

test_scwbrna_matrix_log_normalize_publication_contract <- function() {
  .rna_activate(); x <- .rna_fixture()
  on.exit({try(scworkbench::wb_close_bundle(x$bundle), silent = TRUE);
    unlink(x$root, recursive = TRUE, force = TRUE)}, add = TRUE)
  values <- as.matrix(scworkbench::wb_slice(x$bundle, "RNA",
    x$features, x$cells))
  first <- scworkbench::wb_session_run_op(scworkbench::wb_session_new(),
    x$bundle, "matrix_log_normalize", inputs = list(matrix = "RNA",
      cell_set = "all", min_cells = 1L, output_matrix_id = "RNA_log",
      scale_factor = 1000, chunk_size = 2L, overwrite = FALSE))
  staged <- scworkbench::wb_session_view(first$session)
  expected <- log1p(t(t(values) * (1000 / colSums(values))))
  observed <- as.matrix(scworkbench::wb_slice(staged, "RNA_log",
    x$features, x$cells))
  stopifnot(isTRUE(all.equal(observed, expected, tolerance = 1e-10,
      check.attributes = FALSE)),
    first$run$outputs$matrix$fragment_manifest$fragment_count == 1L,
    first$run$outputs$summary$table$n_fragments == 2L,
    first$run$outputs$summary$table$n_zero_library_cells[[1]] == 0L)
  promoted <- scworkbench::wb_session_promote_current(x$bundle,
    first$session, outputs = "summary")
  stopifnot(all(promoted$promoted$status == "ok"),
    "RNA_log" %in% scworkbench::wb_matrices(x$bundle)$matrix_id,
    isTRUE(scworkbench::wb_bundle_validation_report(x$root, "content")$ok))

  before <- as.matrix(scworkbench::wb_slice(x$bundle, "RNA_log",
    x$features, x$cells))
  options(scworkbench.operation_pack_v3_fragment_test_hook =
    function(event, fragment_ordinal, ...) {
      if (identical(event, "before_fragment_write") &&
          fragment_ordinal == 2L) stop("injected second fragment failure")
    })
  on.exit(options(scworkbench.operation_pack_v3_fragment_test_hook = NULL),
    add = TRUE)
  failed <- try(scworkbench::wb_session_run_op(scworkbench::wb_session_new(),
    x$bundle, "matrix_log_normalize", inputs = list(matrix = "RNA",
      cell_set = "all", min_cells = 1L, output_matrix_id = "RNA_log",
      scale_factor = 2000, chunk_size = 2L, overwrite = TRUE)), silent = TRUE)
  options(scworkbench.operation_pack_v3_fragment_test_hook = NULL)
  stopifnot(inherits(failed, "try-error"), identical(before,
    as.matrix(scworkbench::wb_slice(x$bundle, "RNA_log", x$features,
      x$cells))))

  replacement <- scworkbench::wb_session_run_op(
    scworkbench::wb_session_new(), x$bundle, "matrix_log_normalize",
    inputs = list(matrix = "RNA", cell_set = "all", min_cells = 1L,
      output_matrix_id = "RNA_log", scale_factor = 2000,
      chunk_size = 2L, overwrite = TRUE))
  replaced <- scworkbench::wb_session_promote_current(x$bundle,
    replacement$session, outputs = "summary")
  after <- as.matrix(scworkbench::wb_slice(x$bundle, "RNA_log",
    x$features, x$cells))
  stopifnot(all(replaced$promoted$status == "ok"), !identical(before, after),
    isTRUE(scworkbench::wb_bundle_validation_report(x$root, "content")$ok))
  TRUE
}

test_scwbrna_zero_library_logical_partition_contract <- function() {
  .rna_activate(); root <- tempfile("scwbrna-zero-")
  b <- scworkbench::wb_init_bundle(root)
  on.exit({if (!is.null(b)) try(scworkbench::wb_close_bundle(b), silent = TRUE); unlink(root, recursive = TRUE)}, add = TRUE)
  features <- c("g1", "g2"); cells <- c("positive_library", "zero_library")
  counts <- matrix(c(1, 2, 0, 0), 2L, dimnames = list(features, cells))
  scworkbench::wb_define_cells(b, cells)
  scworkbench::wb_attach_matrix(b, "RNA", Matrix::Matrix(counts, sparse = TRUE), feature_type = "gene")
  expected <- cbind(log1p(c(1, 2) * (1000 / 3)), c(0, 0)); dimnames(expected) <- list(features, cells)
  for (chunk in c(1L, 2L)) {
    target <- paste0("RNA_log_chunk", chunk)
    audited <- scworkbench::wb_operation_pack_sdk_run(b, "scwbrna::matrix_log_normalize", list(matrix = "RNA", output_matrix_id = target, scale_factor = 1000, chunk_size = chunk, min_cells = 1L))
    if (!audited$ok) stop(audited$error)
    result <- audited$result; summary <- result$run$outputs$summary$table
    stopifnot(summary$n_zero_library_cells == 1L, summary$n_fragments == length(cells) / chunk,
      audited$read_observations[[1L]]$call_count == length(cells) / chunk,
      result$run$outputs$matrix$fragment_manifest$fragment_count == 1L)
    p <- scworkbench::wb_session_promote_current(b, result$session, outputs = "summary")
    stopifnot(all(p$promoted$status == "ok"), isTRUE(all.equal(as.matrix(scworkbench::wb_slice(b, target, features, cells)), expected, tolerance = 1e-14)))
    scworkbench::wb_session_discard(result$session)
    parts <- scworkbench::wb_matrix_fragments(b, target)
    stopifnot(nrow(parts) == 1L, identical(as.character(jsonlite::fromJSON(parts$cell_ids_json[[1L]])), cells))
  }
  scworkbench::wb_close_bundle(b); b <- NULL
  stopifnot(scworkbench::wb_bundle_validation_report(root, "recipient")$ok)
  TRUE
}

test_scwbrna_suffix_contract <- function() {
  .rna_activate(); x <- .rna_fixture()
  on.exit({scworkbench::wb_close_bundle(x$bundle)
    unlink(x$root, recursive = TRUE, force = TRUE)}, add = TRUE)
  op <- "scwbrna::cell_suffix_label"
  iface <- scworkbench::wb_op_interface(op)
  field <- Filter(function(p) p$name == "mapping", iface$params)
  stopifnot(length(field) == 1L, field[[1]]$type == "list",
    grepl("unique nonblank suffixes", field[[1]]$help),
    is.null(iface$scientific_arguments$mapping))
  ids <- x$cells[c(1, 2, 4)]
  run <- function(...) scworkbench::wb_session_run_op(scworkbench::wb_session_new(),
    x$bundle, op, inputs = list(cell_ids = ids, min_cells = 1L, ...))
  before <- .rna_committed_state(x$bundle)
  for (bad in list(list(A = "first", A = "second"), list(" " = "x"),
      list(A = " "), list(A = NA_character_), list(A = c(b = "c")),
      list(A = c("two", "values")), data.frame(A = "a"), list("a"),
      list(A = 1), list(), c(A = "a"))) {
    err <- try(run(mapping = bad), silent = TRUE)
    stopifnot(inherits(err, "try-error"))
  }
  stopifnot(identical(before, .rna_committed_state(x$bundle)))
  raw <- run()
  tab <- raw$run$outputs$label_table
  stopifnot(identical(tab$table$label, c("A", "B", "Z")),
    tab$meta$mapping$origin == "default", is.null(tab$meta$mapping$codebook),
    identical(tab$meta$mapping$unmapped, list()))
  scworkbench::wb_session_discard(raw$session)
  book <- list(Q = "unused", A = "yes")
  z <- run(mapping = book)
  tab <- z$run$outputs$label_table
  m <- tab$meta$mapping
  dep <- z$run$inputs$registry_dependencies[[1]]
  stopifnot(identical(tab$table$cell_id, ids),
    identical(tab$table$label, c("yes", "UNKNOWN", "UNKNOWN")),
    identical(m$codebook, book), identical(m$observed, list("A", "B", "Z")),
    identical(m$unmapped, list("B", "Z")), m$universe$count == length(ids),
    dep$name == m$universe$registry_read, dep$count == length(ids),
    nzchar(dep$content_identity$sha256))
  p <- scworkbench::wb_session_promote_current(x$bundle, z$session,
    outputs = c("labels", "label_table"), name_prefix = "rna", created_by = "test")
  scworkbench::wb_session_discard(z$session)
  sid <- p$provenance_snapshot_id
  i <- scworkbench::wb_prov_run_replay_inputs(x$bundle, z$run$run_id, sid)$inputs
  stopifnot(identical(i$cell_ids, ids), identical(i$mapping[names(book)], book),
    i$sep == "-", i$default_label == "UNKNOWN")
  replay <- scworkbench::wb_prov_validate_replay(x$bundle, sid,
    profile = "strict", strict = TRUE)
  stopifnot(isTRUE(replay$summary$valid), length(replay$per_output$output_match) == 2L,
    all(replay$per_output$output_match))
  scworkbench::wb_session_discard(replay$replay_session)
  TRUE
}
