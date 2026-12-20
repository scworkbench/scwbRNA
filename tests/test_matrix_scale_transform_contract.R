# Generic arithmetic qualification: unequal sums prove this is not normalization.
test_matrix_scale_transform_contract <- function(output_root = tempfile("rna-scale-contract-")) {
  library(scworkbench)
  wb_operation_pack_load('scwbRNA')
  dir.create(output_root,recursive=TRUE,showWarnings=FALSE)
  b<-wb_init_bundle(file.path(output_root,'bundle'))
  on.exit(if(!is.null(b))try(wb_close_bundle(b),silent=TRUE),add=TRUE)
  cells<-c('c10','c2','c1','c4','c3'); features<-c('g3','g1','g2')
  wb_define_cells(b,c(cells,'outside'))
  x<-matrix(c(.25,.75,0, 0,1,1, .5,1.5,0, .25,0,.25, 0,0,0),3,
    dimnames=list(features,cells))
  wb_attach_matrix(b,'source',Matrix::Matrix(x,sparse=TRUE),cell_ids=cells,
    layer='relative_expression',feature_type='gene')
  # The same proportions on a genuine integer count scale.
  wb_attach_matrix(b,'counts',Matrix::Matrix(4*x,sparse=TRUE),cell_ids=cells,
    layer='counts',feature_type='gene')
  signed<-x;signed[1,'c4']<--.25
  wb_attach_matrix(b,'signed',Matrix::Matrix(signed,sparse=TRUE),cell_ids=cells,
    layer='continuous_scores',feature_type='gene')
  selected<-cells[c(4,1,2,5)];wb_set_create(b,'chosen',selected)
  effective<-cells[c(1,2,4,5)]
  inventory<-function()list(matrices=wb_matrices(b)$matrix_id,artifacts=wb_art_list(b)$artifact_id)
  before<-inventory()
  common<-list(matrix='source',output_matrix_id='log_rho',output_layer='log_scaled_rho',
    scale_factor=10000,transform='log1p',cell_set='set:chosen',chunk_size=2L,min_cells=1L)
  for(change in list(list(scale_factor=0),list(scale_factor=Inf),
      list(transform='unknown'),list(input_domain='signed'),
      list(output_layer='bad\nlayer'),list(matrix='signed'))) {
    e<-tryCatch(wb_session_run_op(wb_session_new(),b,'scwbrna::matrix_scale_transform',
      inputs=modifyList(common,change)),error=identity)
    stopifnot(inherits(e,'error'),identical(inventory(),before))
    cat('EXPECTED_REJECTION ',conditionMessage(e),'\n',sep='')
  }
  started<-proc.time()[['elapsed']]
  run<-wb_session_run_op(wb_session_new(),b,'scwbrna::matrix_scale_transform',inputs=common)
  elapsed<-proc.time()[['elapsed']]-started
  expected<-matrix(c(log(2501),log(7501),0, 0,log(10001),log(10001),
    log(2501),0,log(2501), 0,0,0),3,dimnames=list(features,effective))
  actual<-as.matrix(wb_slice(run$session$staging_bundle,'log_rho'))
  stopifnot(identical(dimnames(actual),dimnames(expected)),max(abs(actual-expected))<1e-14,
    identical(wb_matrix_info(run$session$staging_bundle,'log_rho')$layer,'log_scaled_rho'))
  summary<-run$run$outputs$summary$table
  stopifnot(!summary$column_renormalization,summary$scale_factor==10000,
    summary$formula=='log1p(scale_factor * x)',summary$max_block_elements==6,
    summary$n_cells==4L,summary$n_features==3L)
  # Registered staged downstream consumption is another explicit scalar step.
  consumer<-wb_session_run_op(run$session,b,'scwbrna::matrix_scale_transform',inputs=list(
    matrix=wb_ref_run(run$run$run_id,'matrix'),output_matrix_id='half_log',
    output_layer='half_log_scaled_rho',scale_factor=.5,transform='identity',
    chunk_size=2L,min_cells=1L))
  stopifnot(max(abs(as.matrix(wb_slice(consumer$session$staging_bundle,'half_log'))-.5*expected))<1e-14,
    run$run$run_id%in%consumer$run$inputs$parents)
  p<-wb_session_promote_current(b,consumer$session,outputs=list(
    wb_ref_run(run$run$run_id,'summary'),wb_ref_run(consumer$run$run_id,'summary')))
  stopifnot(all(p$promoted$status=='ok'),max(abs(as.matrix(wb_slice(b,'log_rho'))-expected))<1e-14)
  producer<-wb_prov_run_details(b,run$run$run_id)
  binds<-producer$entity_bindings
  stopifnot(any(binds$direction=='input' & binds$entity_kind=='matrix' & binds$entity_id=='source'),
    any(binds$direction=='output' & binds$entity_kind=='matrix' & binds$entity_id=='log_rho'),
    identical(wb_matrix_info(b,'log_rho')$layer,'log_scaled_rho'))
  invisible(wb_session_discard(consumer$session))
  fresh<-wb_session_run_op(wb_session_new(),b,'scwbrna::matrix_scale_transform',inputs=list(
    matrix='half_log',output_matrix_id='restored_log',output_layer='log_scaled_rho',
    scale_factor=2,transform='identity',chunk_size=2L,min_cells=1L))
  stopifnot(max(abs(as.matrix(wb_slice(fresh$session$staging_bundle,'restored_log'))-expected))<1e-14)
  pp<-wb_session_promote_current(b,fresh$session,outputs='summary');stopifnot(all(pp$promoted$status=='ok'))
  invisible(wb_session_discard(fresh$session))
  signed_run<-wb_session_run_op(wb_session_new(),b,'scwbrna::matrix_scale_transform',inputs=list(
    matrix='signed',output_matrix_id='signed_scaled',output_layer='signed_scaled_scores',
    scale_factor=2,input_domain='signed',chunk_size=2L,min_cells=1L))
  signed_actual<-as.matrix(wb_slice(signed_run$session$staging_bundle,'signed_scaled'))
  stopifnot(identical(signed_actual,signed*2))
  pp<-wb_session_promote_current(b,signed_run$session,outputs='summary');stopifnot(all(pp$promoted$status=='ok'))
  invisible(wb_session_discard(signed_run$session))
  bad<-tryCatch(wb_session_run_op(wb_session_new(),b,'scwbrna::matrix_log_normalize',
    inputs=list(matrix='source',output_matrix_id='invalid',chunk_size=2L,min_cells=1L)),
    error=identity)
  stopifnot(inherits(bad,'error'),grepl('relative_expression',conditionMessage(bad),fixed=TRUE))
  # The original normalizer's default remains library division then CP10k/log1p.
  normal<-wb_session_run_op(wb_session_new(),b,'scwbrna::matrix_log_normalize',inputs=list(
    matrix='counts',output_matrix_id='normal_default',chunk_size=2L,min_cells=1L))
  normal_expected<-matrix(c(log(2501),log(7501),0,0,log(5001),log(5001),
    log(2501),log(7501),0,log(5001),0,log(5001),0,0,0),3,dimnames=list(features,cells))
  stopifnot(max(abs(as.matrix(wb_slice(normal$session$staging_bundle,'normal_default'))-normal_expected))<1e-14,
    identical(wb_matrix_info(normal$session$staging_bundle,'normal_default')$layer,'log1p_cp10000'),
    max(abs(normal_expected[,effective]-expected))>.5)
  pp<-wb_session_promote_current(b,normal$session,outputs='summary');stopifnot(all(pp$promoted$status=='ok'))
  invisible(wb_session_discard(normal$session))
  saveRDS(list(expected=expected,source=x,signed_expected=signed*2,normal_expected=normal_expected,
    producer_run=run$run$run_id,elapsed_seconds=elapsed,max_block_elements=summary$max_block_elements,
    formula='log1p(scale_factor * x)',layer='log_scaled_rho'),file.path(output_root,'expected.rds'))
  stopifnot(isTRUE(wb_finalize_recipient_bundle(b)$ready));wb_close_bundle(b);b<-NULL
  fs::dir_copy(file.path(output_root,'bundle'),file.path(output_root,'relocated'))
  cat('PURE_SCALE_LOG_ARITHMETIC_AND_LIFECYCLE_PASS\n');TRUE
}

test_matrix_scale_transform_invalid_values <- function() {
  f<-getFromNamespace('.rna_scale_transform_values','scwbRNA')
  for(value in list(NA_real_,NaN,Inf,-Inf))stopifnot(inherits(tryCatch(
    f(matrix(value,1),2,'log1p','nonnegative'),error=identity),'error'))
  stopifnot(inherits(tryCatch(f(matrix(1e308,1),10,'identity','nonnegative'),error=identity),'error'),
    inherits(tryCatch(f(matrix(-1,1),2,'log1p','signed'),error=identity),'error'))
  cat('NONFINITE_OVERFLOW_AND_LOG_DOMAIN_REJECTION_PASS\n');TRUE
}
