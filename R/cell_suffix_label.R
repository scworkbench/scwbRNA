.run_cell_suffix_label <- function(readers, writers, params, context) {
  axis <- readers$session_cells()
  cells <- as.character(unlist(axis$cell_id, use.names = FALSE))
  sep <- as.character(params$sep %||% "-")[1]
  .rna_assert(nzchar(sep), "sep must be a non-empty string")
  suffix <- sub(paste0("^.*", gsub("([.|()\\^{}+$*?]|\\[|\\]|\\\\)",
    "\\\\\\1", sep), ""), "", cells)
  label <- suffix
  mapping <- params$mapping
  observed <- unique(suffix)
  fallback <- params$default_label %||% "UNKNOWN"
  if (!is.null(mapping)) {
    keys <- names(mapping)
    .rna_assert(is.list(mapping) && !is.data.frame(mapping) &&
      length(keys) > 0L && !anyNA(keys) && all(nzchar(trimws(keys))) &&
      !anyDuplicated(keys), "mapping requires unique, nonempty suffix keys")
    .rna_assert(all(vapply(mapping, function(x) is.character(x) &&
      length(x) == 1L && !is.na(x) && nzchar(trimws(x)) &&
      is.null(names(x)), logical(1))), "mapping labels must be nonempty strings")
    label <- unname(vapply(mapping, identity, character(1))[suffix])
    label[is.na(label)] <- fallback
  }
  evidence <- list(origin = if (is.null(mapping)) "default" else "manual",
    codebook = mapping, observed = as.list(observed),
    unmapped = if (is.null(mapping)) list() else as.list(setdiff(observed, keys)),
    universe = list(count = length(cells), registry_read = "session_cells"))
  vector <- scworkbench::wb_prim_cell_vector(stats::setNames(label, cells),
    value_type = "categorical")
  table <- scworkbench::wb_prim_obs_table(data.frame(cell_id = cells,
    suffix = suffix, label = label, stringsAsFactors = FALSE),
    table_type = "cell_suffix_label", entity_kind = "cell",
    meta = list(sep = sep, default_label = fallback, mapping = evidence))
  writers$write_terminal_primitive("labels", vector)
  writers$write_terminal_primitive("label_table", table)
  invisible(list(status = "ok"))
}
