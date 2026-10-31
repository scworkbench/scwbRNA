# Pure scalar arithmetic: column library totals are never consulted.
.run_matrix_scale_transform <- function(readers, writers, params, context) {
  scale <- as.numeric(params$scale_factor)
  transform <- as.character(params$transform)
  domain <- as.character(params$input_domain)
  .rna_assert(length(scale)==1L && is.finite(scale) && scale>0,
    "matrix_scale_transform: scale_factor must be positive and finite")
  .rna_assert(transform %in% c("identity","log1p") &&
      domain %in% c("nonnegative","signed"),
    "matrix_scale_transform: unsupported transform or input domain")
  .rna_assert(!(transform=="log1p" && domain=="signed"),
    "matrix_scale_transform: log1p requires the nonnegative input policy")
  layer <- scworkbench::wb_matrix_layer_semantics(params$output_layer)
  cap <- context$typed_slice_reads$matrix_chunks
  features <- as.character(cap$features); cells <- as.character(cap$cells)
  handle <- writers$open_matrix_fragments("matrix")
  parts <- 0L; largest_block <- 0
  for (source in handle$source_fragments) {
    source_cells <- cells[seq.int(source$cell_start,length.out=source$cell_count)]
    for (part in scworkbench::wb_partition_axis(source_cells,params$chunk_size)) {
      block <- readers$matrix_chunks(features=features,cells=part)
      result <- .rna_scale_transform_values(as.matrix(block$values),scale,transform,domain)
      dimnames(result) <- list(features,part)
      handle$write_fragment(source$ordinal,result,features,part)
      parts <- parts+1L; largest_block <- max(largest_block,length(result))
    }
  }
  formula <- if(transform=="log1p") "log1p(scale_factor * x)" else "scale_factor * x"
  handle$finish(semantic_metadata=list(matrix_layer_semantics_v1=layer,
    source="matrix_scale_transform",source_matrix_id=context$input_ids$matrix,
    scale_factor=scale,transform=transform,input_domain=domain,formula=formula,
    column_renormalization=FALSE,description=paste0("Pure elementwise ",formula)))
  writers$write_terminal_primitive("summary",scworkbench::wb_prim_obs_table(
    data.frame(source_matrix_id=context$input_ids$matrix,
      output_matrix_id=params$output_matrix_id,output_layer=params$output_layer,
      scale_factor=scale,transform=transform,input_domain=domain,formula=formula,
      column_renormalization=FALSE,n_features=length(features),n_cells=length(cells),
      n_fragments=parts,max_block_elements=largest_block,
      chunk_size=as.integer(params$chunk_size),storage_representation="bpcells_uncompressed_double",
      stringsAsFactors=FALSE),table_type="matrix_scale_transform_summary",entity_kind="matrix"))
  invisible(list(status="ok"))
}

.rna_scale_transform_values <- function(values, scale, transform, domain) {
  .rna_assert(all(is.finite(values)),
    "matrix_scale_transform: input values must be finite")
  .rna_assert(domain=="signed" || all(values>=0),
    "matrix_scale_transform: nonnegative input policy rejects negative values")
  result <- values*scale
  .rna_assert(all(is.finite(result)),
    "matrix_scale_transform: scaled values overflow the finite numeric domain")
  if (transform=="log1p") {
    .rna_assert(all(result > -1),"matrix_scale_transform: invalid log1p domain")
    result <- log1p(result)
  }
  .rna_assert(all(is.finite(result)),"matrix_scale_transform: output values must be finite")
  result
}
