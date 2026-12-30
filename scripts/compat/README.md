# Downstream cache compatibility

Run from the cache checkout with Python 3.12 or later and Rust 1.100.1.

```sh
python3 scripts/compat/check_consumers.py \
    --projects ../ --target-dir target/consumer-compat --offline
```

Each consumer is archived at its current local commit. The default checks
require exactly one crates.io cache entry in each Cargo.lock and build
with `--locked`. The runner also checks the resolved source and executes
the cache-specific CLI and library tests. It never rewrites consumer code.
Use `--check-only` for compilation and dependency checks alone. To test
a compatible candidate explicitly, pass `--cache /path/to/checkout`.
Only the temporary copy may resolve the candidate and update its lock.

Rebuild shared files written by 0.2.1 before using 0.3.0, even when their
version fields say v1. Keep the sparse SpliceQC scratch file `KIRAEXP1`
separate from the dense `KIRAMTX` file. SpliceQC expects only explicitly
annotated Gene Expression features. ATAC exports Peaks. The matrix CLI
uses stable feature IDs by default and prints display names with
`var --symbols`. The CLI readers use private snapshots for arbitrary paths.
