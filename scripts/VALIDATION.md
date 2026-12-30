# Real-data validation

The validator checks 10x Matrix Market exchange (MEX) files against the
serialized KORG cache and a new H5AD file. SciPy loads the original coordinate
matrix. The Rust example writes a KORG v1 cache through the public writer
and checks it with the strict reader. A separate Python reader checks every
CSC pointer, index and count alongside both axes, feature types, provenance,
library sizes, per-feature totals and detection counts. AnnData then reads
the exported cell-by-feature H5AD and verifies its sparse data and axis labels.
Comparison controls detect a swapped barcode pair and an altered count.

The example also writes a dense expression cache for up to 64 expressed
RNA features across the first 127 cells. It uses natural-log CP10K based on
the full RNA library of each cell. NumPy computes the numbers independently
from the original MEX data, comparing all selected values at a relative
tolerance of 1e-6 and an absolute tolerance of 1e-7. With `--scanpy`, the
validator also checks against `normalize_total(target_sum=1e4)` followed by
`log1p` on the RNA subset. RNA/ADT data exercise the
distinction between RNA library size and the all-feature denominator.

The dense expression check reads the shared `KIRAMTX` format. The sparse
`KIRAEXP1` file produced in kira-spliceqc's scratch directory is a separate
implementation detail and requires that tool's own reader.

## Public input data

- [PBMC 3k filtered matrices](https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz).
  Archive SHA-256 `847d6ebd9a1ec9a768f2be7e40ca42cbfe75ebeb6d76a4c24167041699dc28b5`.
- [PBMC 5k with Gene Expression and Antibody Capture](https://cf.10xgenomics.com/samples/cell-exp/3.0.2/5k_pbmc_protein_v3/5k_pbmc_protein_v3_filtered_feature_bc_matrix.tar.gz).
  Archive SHA-256 `12e507a7abed5d3d6c55b1836b24d52b311787b1b6f777f24086b9ee650ced54`.

Extract each archive and use the directory containing `matrix.mtx[.gz]`,
`barcodes.tsv[.gz]`, and `features.tsv[.gz]` or `genes.tsv[.gz]`.

## Run the comparison

The paired run used Python 3.12 and the versions below. Use the same
interpreter and package versions for both builds.

```sh
python3 -m venv /tmp/kira-mex-validation
/tmp/kira-mex-validation/bin/python -m pip install \
  scipy==1.18.1 anndata==0.13.5 numpy==2.5.5 scanpy==1.12.6
cargo build --release --example validate_mex
/tmp/kira-mex-validation/bin/python scripts/validate_mex.py /path/to/mex \
  --binary target/release/examples/validate_mex --scanpy --report /tmp/kira-mex.json
```

Use `--baseline /path/to/old/validate_mex` to run paired measurements.
The validator alternates execution order and compares final KORG and dense
cache bytes by SHA-256. The baseline must write the same v1 formats and use the same input arrays
and output files. For builds without `modality_stats`, calculate the RNA
denominator by summing counts for gene-expression rows of each cell.
The new reader also exports RNA library sizes and detection counts for
comparison against SciPy in every cell outside timed sections.
Use source SHA-256, count totals and axis dimensions to verify both runs
used the same input. The default seven repetitions each start a fresh
process. Rust separately times a durable write and three opens immediately
afterwards. The opens measure a warm filesystem cache. Peak RSS is reported
by `/usr/bin/time` for the whole Rust process, including input arrays and
numeric checks. Compare medians on the same host and storage with other
workloads idle. Timings do not include SciPy conversion or H5AD I/O.

## Historical measurements for 1730a6b and 44b417e

These timings predate the final v1 headers. Neither historical revision is
a compatible byte-comparison baseline for current output.

Seven paired runs per dataset on the same machine, alternating the first
binary in each pair. Both binaries used release builds with Rust 1.100.1.
The paired run used NumPy 2.5.5 with Scanpy 1.12.6. All times are medians
in milliseconds. Peak RSS is in MiB. These are observations, not thresholds.

| Dataset | Revision | Write | Strict | Trusted | Header | Peak RSS |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| PBMC 3k | baseline | 72.400 | 19.399 | 0.325 | 0.026 | 54.97 |
| PBMC 3k | updated | 72.545 | 12.483 | 0.336 | 0.026 | 54.92 |
| PBMC 5k RNA + ADT | baseline | 343.199 | 70.179 | 0.357 | 0.029 | 191.95 |
| PBMC 5k RNA + ADT | updated | 329.884 | 48.404 | 0.392 | 0.033 | 191.48 |

All 2,286,884 and 9,418,199 nonzeros, respectively, matched. The KORG
and expression outputs were byte-identical across builds. The updated
RNA summaries matched the independent library sizes and detected-feature
counts in all 7,947 cells. In PBMC 5k the mixed sum was 48,311,385 and the
RNA-only sum was 32,226,290. All 5,247 RNA denominators differed from the
mixed totals. Both expression subsets matched NumPy and Scanpy with zero
maximum absolute error after conversion to float32 (8,128 values each).

The extra RNA summary checks run after the timed operations and contribute
to the updated process RSS. No cold-cache, large atlas or velocity performance
claims follow from this comparison. The H5AD check uses the Python adapter
and does not imply native HDF5 support in the Rust crate.
