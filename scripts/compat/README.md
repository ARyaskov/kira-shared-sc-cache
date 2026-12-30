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

Deploy updated readers before enabling KORG 1.2 or expression v2 output in
shared workflows. The 0.2.1 reader cannot open either newer format, and its
old writer accepted inputs that stricter readers can reject. Retain legacy
artifacts until new readers have verified them. The `kira-spliceqc` internal
`KIRAEXP1` scratch format is independent of shared `KIRAMTX` expression caches.

The rehearsal checks migration of stable feature IDs, observation and sample
labels, the ATAC `Peaks` feature type and legacy fallbacks. SpliceQC accepts
caches without legacy feature type metadata and rejects known non-RNA
features with an explicit diagnostic. A mixed-modality input must first be
filtered to RNA so its library sizes have the right denominator.

Run `python3 scripts/compat/check_legacy.py` with the published 0.2.1
sources and their dependencies in Cargo's local registry cache. It writes
both legacy formats and reads them through the checkout, including an
empty cell and a non-square matrix. Negative controls cover an explicit
zero and a repeated barcode accepted by 0.2.1. Rebuild those snapshots
from the original matrix, removing structural zeros and resolving duplicate
keys with original sample identities. Never merge or suffix cells silently.

The migration script targets matrix `30ed486`, ATAC `eb05cbc` and spliceqc
`8fc91bc`. It fails when a replacement is ambiguous. Apply the equivalent
source changes in the consuming projects when switching their dependencies.
Deploy exact integer expression v3 output only with readers that explicitly
call the integer API. Keep a separate cache directory during a mixed rollout.
