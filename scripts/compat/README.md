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
labels, the ATAC `Peaks` feature type and missing metadata. SpliceQC accepts
caches without feature type metadata and rejects known non-RNA
features with an explicit diagnostic. A mixed-modality input must first be
filtered to RNA so its library sizes have the right denominator.

The migration script targets matrix `30ed486`, ATAC `eb05cbc` and spliceqc
`8fc91bc`. It fails when a replacement is ambiguous. Apply the equivalent
source changes in the consuming projects when switching their dependencies.
Use the integer API for exact u64 expression values.
