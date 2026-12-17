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

All five methods retain their full scientific parameter schemas, defaults and
arithmetic. Labels use an explicit selected-session-axis reader. QC owns explicit
and pattern-selected mitochondrial/ribosomal groups, optional metric groups,
integer-count validation and zero-count percentage conventions. HVG reads declared
matrix feature annotations and preserves its formulas, ranking and filters;
batch-aware selection remains explicitly unsupported.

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
