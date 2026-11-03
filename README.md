# scwbRNA

This ABI-v3 operation pack contains `cell_suffix_label`,
`rna_qc_metrics`, `hvg_select`, `matrix_log_normalize`, and
`matrix_scale_transform`. The recorded standard profile selects the original
four operations; this development candidate adds the pure scalar transform.
Installation is inert; explicit scworkbench activation is required.

The pack uses operation-pack ABI v3 only. `cell_suffix_label` receives an
authenticated, ordered session-cell axis without a fake matrix input;
`rna_qc_metrics` owns mitochondrial and ribosomal selection and emits one
atomic bounded metric family; `hvg_select` reads typed matrix chunks plus an
authenticated matrix-bound `feature_type` snapshot. Core rejects missing,
foreign, duplicate, or reordered cells, incomplete optional metric groups,
and mutated or cross-matrix annotation evidence. `matrix_log_normalize`
streams authenticated matrix slices into a closed, fragment-backed output;
core alone publishes or atomically replaces the matrix and its terminal
summary during promotion.

Activate and invoke it with:

```r
wb_operation_pack_activate(system.file(
  "scworkbench", "operation-pack.json", package = "scwbRNA"
))
wb_session_run_op(session, bundle, "scwbrna::hvg_select", inputs = list(
  matrix = "RNA", n_features = 2000L, feature_type = "gene"
))
wb_session_run_op(session, bundle, "scwbrna::matrix_log_normalize",
  inputs = list(matrix = "RNA", output_matrix_id = "RNA_log1p",
    scale_factor = 10000, overwrite = FALSE))
```

The four packed methods preserve the pinned former-core defaults, terminal
primitive identities, promotion closure, replay equivalence, and effective
parameter records. Batch-aware HVG selection remains explicitly unsupported;
the pack makes no claim to contain PCA, UMAP, or biological
annotation methods.

## Pure scalar transforms

`scwbrna::matrix_scale_transform` computes `scale_factor * x` or
`log1p(scale_factor * x)` without dividing by any column sum. Supply
`output_matrix_id` and `output_layer`. `scale_factor` defaults to1 and must be
positive and finite; `transform` defaults to `identity` and can be `log1p`.
`input_domain="nonnegative"` is the default. Explicit `"signed"` permits signed
values only for the linear identity mode; arbitrary signed contrasts are not
accepted by the log mode. Nonfinite values, overflow and invalid log domains
reject rather than clip, zero or silently change the calculation.

Use `scale_factor=10000, transform="log1p"` for decoded relative expression.
Column sums are never consulted, even when they differ slightly from1.
The original `matrix_log_normalize` retains its distinct CP10k/library-division
behavior and defaults.

The new operation writes continuous double fragments with explicit retained
layer semantics and requires core>=0.1.1. This compatibility floor applies to
the whole candidate pack; the four original operation definitions are unchanged.
One cell block is read once, transformed and written in source-fragment order.
At most the current feature-by-cell block and arithmetic/writer copies are
materialized; no complete source matrix or per-cell library-sum vector is built.
Chunk size bounds block input, not total process RSS. Scientific meanings of the
chosen output-layer label remain the caller's responsibility.

## Current logical IO migration

All five methods retain their full scientific parameter schemas, defaults and
arithmetic. `cell_suffix_label` uses an explicit selected-session-axis dependency;
HVG reads declared matrix feature annotations. QC families declare finite required
and optional metric groups over the inherited matrix cells. Feature tables retain
their actual supplied associations and order.

Matrix callbacks read ordered logical partitions through `context$inputs$matrix`
and `readers$matrix_chunks`, and write `open_matrix` / `write_block`. Core owns
physical consolidation, native axes/layers, source/preimage checks and add-or-replace
publication. Summary block counters retain actual authored-block counts; they do
not prescribe retained physical fragmentation. Normalization still divides by
per-cell library totals with its original zero convention. Pure scale/log never
consults library totals; its input-domain and explicit output-layer policies remain.
All related terminal reports and matrices have explicit required promotion closure.
No old dispatch facade or retained registry request/receipt snapshot tree is used.

Run `Rscript tests/run_contract_tests.R` with matching private core/RNA installs.
The original historical hashes remain in the fixture as history; current tests
check original scientific values and current native/axis/publication behavior.
