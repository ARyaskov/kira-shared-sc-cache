# Downstream cache migration rehearsal

Run from the cache checkout with Python 3.12 or later and Rust 1.100.1.

```sh
python3 scripts/compat/check_consumers.py \
    --projects ../ --target-dir target/consumer-compat --offline
```

The command archives committed sources from adjacent `kira-matrix`,
`kira-atac` and `kira-spliceqc` checkouts and updates the API calls in temporary
copies. It builds the consumers against the selected cache source via Cargo
command-line patch settings. It prints each checked revision and verifies
that each dependency tree has only one cache version. No downstream checkout
or committed lockfile is changed. Use `--check-only` for compile checks only.

Upgrade producers and readers together and rebuild all shared caches.
The `kira-spliceqc` internal
`KIRAEXP1` scratch format is independent of shared `KIRAMTX` expression caches.

The rehearsal checks migration of stable feature IDs, observation and sample
labels and the ATAC `Peaks` feature type. SpliceQC requires explicit
`Gene Expression` types for all rows. Rebuild unannotated caches with
verified RNA annotations. Filter mixed-modality inputs to RNA before QC
so the library size includes only the intended features.

The migration script targets matrix `30ed486`, ATAC `eb05cbc` and spliceqc
`8fc91bc`. It fails when a replacement is ambiguous. Apply the equivalent
source changes in the consuming projects when switching their dependencies.
The matrix CLI selects f32 or exact u64 from a single private snapshot, prints
stable feature IDs by default, supports `var --symbols`, reports transform
metadata in `inspect` and rejects integer accumulation overflow.

The staged CLI readers use safe snapshots for user-supplied files. Budget
one cache-sized allocation per open snapshot. Only a caller that controls
the file throughout the lifetime of the view can opt into unsafe mmap.
