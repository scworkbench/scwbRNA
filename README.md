# scwbRNA

The selected current-contract pack contains `cell_suffix_label`,
`rna_qc_metrics`, `hvg_select`, `matrix_log_normalize`, and
`matrix_scale_transform`. Installation is inert; activate it explicitly:

```r
library(scworkbench)
wb_operation_pack_load("scwbRNA")
wb_session_run_op(session, bundle, "scwbrna::hvg_select", inputs = list(
  matrix = "RNA", n_features = 2000L, feature_type = "gene"))
```

## Variable genes and peaks in 0.2.0

**The default scoring formula changed.** In 0.2.0, `method = "vst"` runs
Seurat 5 FindVariableFeatures on raw gene or ATAC peak counts. To reproduce
0.1.0 results that used the old default or requested `"vst"`, choose
`method = "log_dispersion"`. Use the original pinned pack for exact historical
replay, including the original method label. Variance and dispersion are unchanged.

With scwbClient and scwbRNA loaded, pass the desired cells to the selection
operation. For example, select peaks on a subset of cells and retain the result.

```r
fit <- wb$ops$scwbrna$hvg_select(matrix = counts, cell_ids = cells,
  method = "vst", n_features = 20000L)
keys <- wb$keep(ranking = fit$selected_features, summary = fit$fit_summary)
ranking <- wb$data(wb$get(keys$ranking$key))
ids <- scwbRNA::selected_feature_ids(ranking)
```

Use `ids` in downstream `features` arguments. For original matrix order use
`input_ids[input_ids %in% ids]` and match ranks by ID. The retained table
contains every candidate, its score, rank and selection flag. The helper
returns an ID vector without registering a separate feature set.

VST fits one mean–variance trend over all candidates after feature exclusions.
Thresholds filter the resulting scores. The fit holds the sparse count matrix
in memory. Chunk size controls reads only. A small or constant dataset can
fail to support a trend. Batch-aware selection is unsupported.

Labels use an explicit selected-session-axis reader. QC owns explicit
and pattern-selected mitochondrial/ribosomal groups, optional metric groups,
integer-count validation and zero-count percentage conventions.

`matrix_log_normalize` computes `log1p(counts / library_size * scale_factor)`
with its original CP10k default and zero-library convention.
`matrix_scale_transform` computes `scale_factor * x` or `log1p(scale_factor * x)`.
Its scale defaults to 1, transform to `identity`, and input domain to `nonnegative`.
Explicit `signed` permits signed values for identity. Nonfinite values, overflow
and invalid log domains reject. Supply `output_matrix_id` and `output_layer` for
pure scaling. The latter method never consults column library totals.

Matrix callbacks read ordered logical partitions through `context$inputs$matrix`
and `readers$matrix_chunks`, and write `open_matrix` / `write_block`. Core owns
physical consolidation, native axes/layers, source/preimage checks and add-or-replace
publication. Scientific summary counters describe actual authored blocks and block
size; they do not prescribe retained physical fragmentation. Related reports,
matrices, labels and families have explicit required promotion closure.

Registry readers use existing getters and retain minimal actual dependency facts.
Feature tables keep actual supplied associations and order. No old execution
facade or persisted registry/request/receipt snapshot tree is used.

Run `Rscript tests/run_contract_tests.R` with matching private core/RNA installs.
Historical hashes remain in the original fixture; current tests check original
scientific values and current native/axis/publication behavior. The distribution manifest and installed receipt identify the exact
qualified distribution; tests of an arbitrary checkout do not repin it.

## Executable operation examples

* [rna.R](inst/examples/rna.R) — Assign groups from cell IDs, inspect counts, rank variable features and compare two transformations.

Each script creates a temporary bundle. The small datasets and computation
budgets demonstrate the interfaces. Choose settings appropriate to the
scientific question before analyzing real data.

After installing the pack and its dependencies, run an example from the
repository root in a fresh process.

```sh
Rscript --vanilla inst/examples/rna.R
```

The [operation index](inst/scworkbench/examples.tsv) links every operation
to its installed example. With this pack active, use
`wb$guide("scwbrna::cell_suffix_label")` in scwbClient to see the call template,
argument guidance and installed script path.

## Suffix labels

`scwbrna::cell_suffix_label` uses the last component of each selected
cell ID. For example, `mapping = list(A = "case", B = "control")` assigns
`case` to `c2-A`. Keys must be unique. Both keys and labels must be
nonblank strings. Unmatched suffixes receive `default_label` (by default
`"UNKNOWN"`). Omit the mapping to keep each suffix.

Inspect `result$run$outputs$label_table$meta$mapping` for the supplied
codebook (including unused keys), manual or default origin, observed
suffixes in first-seen order and unmapped suffixes. The table rows give
the selected cells in order. The session registry dependency records
their identity. Both outputs are retained together.

## Matrix measurements

Declare raw inputs with `layer = "counts"` on import. RNA QC requires
`feature_type = "gene"`. Library normalization accepts counts across feature
types and publishes the measurement `log1p_relative_counts`. Its display
layer still records the scale factor. The resulting gene matrix is suitable
for the Seurat-style Wilcoxon operations in scwbStatistics.

`matrix_scale_transform` accepts numeric layers subject to its requested
input domain. Choosing an output layer label cannot certify that this
elementwise transform performed library normalization.

## Installed walkthroughs

Use the qualified name with `wb$guide(operation, format = "list")$walkthrough` to locate the installed copy.

- [`scwbrna::matrix_log_normalize`](inst/scworkbench/guides/matrix_log_normalize.md)

## Progress during execution

After reading counts, VST reports assembly, fitting and summarization. The candidate count is the size of the global fit. Seurat does not expose a percentage complete during fitting.
