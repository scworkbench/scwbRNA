The current_scientific_values.rds fixture contains actual original ca701ee RNA
callback values, calculated in the unchanged CPU R4.5.2 SIF against the existing
old_core_reference numerical fixture. It covers all five callbacks; terminal
primitives were checked exactly against real current public dispatch outputs.
Matrix values are captured from original arithmetic (one actual source frame,
partitioned into two cell blocks) and independently checked against the explicit
normalization and pure-scalar formulas. This is scientific expected data, not
an old executor, transport envelope or production compatibility facade.

Generation/provenance: reports/current_rna_migration_20261103/work/capture-original-science.R,
ORIGINAL_SCIENTIFIC_BASELINE.json and STATIC_SCIENCE_AND_PARAMS_PINS.json.
The original old_core_reference hashes remain historical; current native typed
storage and logical physical consolidation do not reuse old layout/hash oracles.
