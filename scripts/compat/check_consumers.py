#!/usr/bin/env python3
"""Check the committed consumers against their locked crates.io dependency."""

import argparse
import json
import os
from pathlib import Path
import subprocess
import tarfile
import tempfile
import tomllib


CONSUMERS = ("kira-matrix", "kira-atac", "kira-spliceqc")


def stage(source, destination):
    destination.mkdir()
    print(f"Staging {source.name} at {subprocess.check_output(['git', '-C', source, 'rev-parse', 'HEAD'], text=True).strip()}", flush=True)
    with subprocess.Popen(
        ["git", "-C", source, "archive", "HEAD"], stdout=subprocess.PIPE
    ) as archive:
        with tarfile.open(fileobj=archive.stdout, mode="r|") as files:
            files.extractall(destination, filter="data")
        if archive.wait():
            raise ValueError(f"git archive failed for {source}")


def verify(args, staged, env):
    cargo = ["cargo", f"+{args.toolchain}"]
    if args.offline:
        cargo.append("--offline")
    for name in CONSUMERS:
        root = staged / name
        lock = tomllib.loads((root / "Cargo.lock").read_text(encoding="utf-8"))
        entries = [p for p in lock["package"] if p["name"] == "kira-shared-sc-cache"]
        registry = "registry+https://github.com/rust-lang/crates.io-index"
        if len(entries) != 1 or entries[0].get("source") != registry or not entries[0].get("checksum"):
            raise ValueError(f"{name} must lock a single cache release from crates.io")
        flags = ["--no-default-features", "--features", "kira"] if name == "kira-matrix" else []
        command = cargo.copy()
        if args.cache:
            # Cargo updates only the archived lockfile for an explicit candidate.
            candidate = args.cache.resolve()
            command.extend(["--config", f"patch.crates-io.kira-shared-sc-cache.path={json.dumps(str(candidate))}"])
            subprocess.run([*command, "check", "--lib", "--bins", *flags], cwd=root, env=env, check=True)
        else:
            subprocess.run([*command, "check", "--locked", "--lib", "--bins", *flags],
                           cwd=root, env=env, check=True)
        graph = subprocess.check_output(
            [*command, "tree", "--locked", "-i", "kira-shared-sc-cache", *flags], cwd=root, env=env, text=True,
        )
        first = graph.splitlines()[0]
        if args.cache:
            if f"({candidate})" not in first:
                raise ValueError(f"{name} did not resolve the selected checkout: {first}")
        elif first != f"kira-shared-sc-cache v{entries[0]['version']}":
            raise ValueError(f"{name} has an unexpected cache source: {first}")
        print(graph, end="", flush=True)
        if args.check_only:
            continue
        targets = {
            "kira-matrix": [
                ("interoperability", "upstream_kira_buffers_are_borrowed_and_cache_cli_is_exact"),
                ("interoperability", "expression_cache_public_sum_uses_dense_row_major_mapping"),
                ("interoperability", "expression_cache_preserves_ids_display_symbols_and_transform"),
                ("interoperability", "exact_expression_cache_dispatch_and_checked_sums"),
                ("consumers", "mex_and_shared_cache_agree_by_original_feature_and_barcode"),
                ("scio_cli", "shared_cache_uses_embedded_keys_for_metadata_and_pseudobulk"),
            ],
            "kira-atac": [("interchange", "shared_cache_preserves_peak_order_and_checks_count_width")],
            "kira-spliceqc": [
                ("pipeline_shared_cache", "shared_cache_read_mmap_validation_and_traversal"),
                ("pipeline_shared_cache", "cache_reads_feature_ids_and_requires_unmixed_rna"),
                ("pipeline_shared_cache", "pipeline_mode_uses_cache_when_present"),
            ],
        }
        for target, test in targets[name]:
            result = subprocess.run(
                [*command, "test", "--locked", *flags, "--test", target, test, "--", "--exact"],
                cwd=root, env=env, check=True, text=True, stdout=subprocess.PIPE,
            )
            print(result.stdout, end="", flush=True)
            if "1 passed" not in result.stdout:
                raise ValueError(f"{name} did not execute the expected test {test}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--projects", type=Path, required=True,
                        help="directory containing the three downstream git checkouts")
    parser.add_argument("--cache", type=Path,
                        help="optional compatible candidate checkout instead of the published crate")
    parser.add_argument("--target-dir", type=Path, required=True, help="Cargo build directory")
    parser.add_argument("--toolchain", default="1.100.1")
    parser.add_argument("--offline", action="store_true")
    parser.add_argument("--check-only", action="store_true")
    args = parser.parse_args()
    env = os.environ.copy()
    env.update(
        CARGO_TARGET_DIR=str(args.target_dir.resolve()),
        CARGO_INCREMENTAL="0",
        CARGO_PROFILE_DEV_DEBUG="0",
        CARGO_PROFILE_TEST_DEBUG="0",
        CARGO_BUILD_JOBS="4",
    )
    with tempfile.TemporaryDirectory(prefix="kira-cache-compat-") as temp:
        staged = Path(temp)
        for name in CONSUMERS:
            stage(args.projects.resolve() / name, staged / name)
        verify(args, staged, env)


if __name__ == "__main__":
    main()
