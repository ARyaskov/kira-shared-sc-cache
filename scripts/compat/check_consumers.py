#!/usr/bin/env python3
"""Rehearse the 0.3 cache migration against committed downstream sources."""

import argparse
import json
import os
from pathlib import Path
import re
import subprocess
import tarfile
import tempfile
import tomllib


CONSUMERS = ("kira-matrix", "kira-atac", "kira-spliceqc")


def substitute(root, relative, before, after):
    path = root / relative
    text = path.read_text(encoding="utf-8")
    if text.count(before) != 1:
        raise ValueError(f"{root.name}/{relative} changed the surrounding migration context")
    path.write_text(text.replace(before, after), encoding="utf-8")


def stage(source, destination, version):
    destination.mkdir()
    print(f"Staging {source.name} at {subprocess.check_output(['git', '-C', source, 'rev-parse', 'HEAD'], text=True).strip()}", flush=True)
    with subprocess.Popen(
        ["git", "-C", source, "archive", "HEAD"], stdout=subprocess.PIPE
    ) as archive:
        with tarfile.open(fileobj=archive.stdout, mode="r|") as files:
            files.extractall(destination, filter="data")
        if archive.wait():
            raise ValueError(f"git archive failed for {source}")
    manifest = destination / "Cargo.toml"
    text = manifest.read_text(encoding="utf-8")
    changed, edits = re.subn(
        r'(^kira-shared-sc-cache\s*=\s*(?:\{\s*version\s*=\s*)?)"0\.2\.1"',
        rf'\g<1>"={version}"',
        text,
        flags=re.MULTILINE,
    )
    if edits != 1:
        raise ValueError(f"{source.name} changed its cache dependency")
    manifest.write_text(changed, encoding="utf-8")


def update_matrix(root):
    path = "src/integration.rs"
    substitute(root, path, "cache.n_genes as u64, cache.n_cells as u64",
               "cache.n_genes() as u64, cache.n_cells() as u64")
    substitute(root, path, "cache.genes as u64, cache.samples as u64",
               "cache.genes() as u64, cache.samples() as u64")
    substitute(root, path, "mode: cache.mode,", """mode: cache.mode(),
        gene_names: cache.gene_names(),
        sample_names: cache.sample_names(),""")
    substitute(root, path, "pub mode: kira_shared_sc_cache::ExprCacheMode,", """pub mode: kira_shared_sc_cache::ExprCacheMode,
    pub gene_names: Option<kira_shared_sc_cache::StringTableView<'a>>,
    pub sample_names: Option<kira_shared_sc_cache::StringTableView<'a>>,""")
    path = "src/execution/mod.rs"
    substitute(root, path, "                    | InputFormat::KiraCache\n            ))",
               "                    | InputFormat::KiraCache\n                    | InputFormat::ExprBin\n            ))")
    substitute(root, path, "identity::bind(cli, &mapping.genes, &mapping.barcodes)?;", """let features = mapping.feature_ids().unwrap_or_else(|| mapping.genes());
            let barcodes = mapping.barcodes();
            if identity::needed(cli) {
                identity::bind(cli, &features.to_vec(), &barcodes.to_vec())?;
            }""")
    substitute(root, path, "&mapping.barcodes\n", "barcodes\n")
    substitute(root, path, "&mapping.genes\n", "features\n")
    substitute(root, path, "for id in axis {", "for id in axis.iter() {")
    substitute(root, path, ".set(mapping.barcodes.clone())", ".set(barcodes.to_vec())")
    substitute(root, path, '''    let shape = matrix.shape;
    match &cli.command {
        Command::Shape(_) => writeln!(stdout, "{}\\t{}", shape.rows, shape.cols)?,''',
        '''    let shape = matrix.shape;
    let input = cli.command.input();
    if identity::needed(cli) {
        if let Some(names) = matrix.gene_names {
            input.resolved_features.set(names.to_vec()).map_err(|_| "feature axis already assigned")?;
        }
        if let Some(names) = matrix.sample_names {
            input.resolved_observations.set(names.to_vec()).map_err(|_| "observation axis already assigned")?;
        }
    }
    identity::resolve(cli, shape, Direction::Columns)?;
    match &cli.command {
        Command::Obs(_) | Command::Var(_) => {
            let ids = if matches!(cli.command, Command::Obs(_)) {
                matrix.sample_names
            } else {
                matrix.gene_names
            };
            if let Some(ids) = ids {
                for id in ids.iter() {
                    writeln!(stdout, "{id:?}")?;
                }
            } else {
                return Err("expression cache has no names for the requested axis".into());
            }
        }
        Command::Shape(_) => writeln!(stdout, "{}\\t{}", shape.rows, shape.cols)?,''')
    substitute(root, path, "expr.bin supports inspect, shape, validate and sum",
               "expr.bin supports inspect, shape, validate, sum, obs and var")

    for path, values in [
        ("tests/interoperability.rs", "&[u32::MAX, 7, 4]"),
        ("tests/consumers.rs", "&[u32::MAX, 3, 5, 11]"),
        ("tests/scio_cli.rs", "&[7, 3]"),
    ]:
        before = f"values_u32: {values},"
        after = before + "\n            ..Default::default()"
        substitute(root, path, before, after)
    path = "tests/consumers.rs"
    substitute(root, path, "assert_eq!(cache.genes, features);", "assert_eq!(cache.genes().to_vec(), features);")
    substitute(root, path, "assert_eq!(cache.barcodes, cells);", "assert_eq!(cache.barcodes().to_vec(), cells);")
    path = "tests/scio_cli.rs"
    substitute(root, path, 'genes: &["g2".into(), "g1".into()],',
               'genes: &["shared".into(), "shared".into()],\n            feature_ids: Some(&["g2".into(), "g1".into()]),')

    with (root / "tests/interoperability.rs").open("a", encoding="utf-8") as tests:
        tests.write(r'''
#[cfg(feature = "kira")]
#[test]
fn expression_cache_preserves_named_axes() {
    use kira_matrix::integration::kira_shared_sc_cache::{
        ExprBinWriteInput, ExprCacheMode, ExprTransform, write_expr_bin_with_metadata,
    };
    let dir = tempfile::tempdir().unwrap();
    let file = dir.path().join("expr.bin");
    write_expr_bin_with_metadata(&file, &ExprBinWriteInput {
        genes: 2, samples: 3, values: &[0.5, 1.0, 2.0, 4.0, 8.0, 16.0],
        mode: ExprCacheMode::Sample, transform: ExprTransform::UNKNOWN,
        gene_names: Some(&["002".into(), "001".into()]),
        sample_names: Some(&["S3".into(), "S1".into(), "S2".into()]),
    }).unwrap();
    for (axis, expected) in [
        ("obs", b"\"S3\"\n\"S1\"\n\"S2\"\n".as_slice()),
        ("var", b"\"002\"\n\"001\"\n".as_slice()),
    ] {
        let result = Command::new(env!("CARGO_BIN_EXE_kira-matrix"))
            .args([axis, "--input"]).arg(&file).output().unwrap();
        assert!(result.status.success(), "{result:?}");
        assert_eq!(result.stdout, expected);
    }
}
''')


def update_atac(root):
    path = "src/interchange.rs"
    substitute(root, path, "            genes: &ids,\n", """            genes: &ids,
            feature_ids: Some(&ids),
            feature_types: Some(&vec!["Peaks".into(); ids.len()]),
""")
    substitute(root, path, "            values_u32: &counts,\n", "            values_u32: &counts,\n            ..Default::default()\n")
    substitute(root, "tests/interchange.rs", '        assert_eq!(m.genes, ["p2", "p1"]);', '''        assert_eq!(m.genes, ["p2", "p1"]);
        let mapped = kira_shared_sc_cache::mmap_shared_cache(&root.join("shared/atac.kira-organelle.bin")).unwrap();
        assert_eq!(mapped.feature_ids().unwrap().to_vec(), ["p2", "p1"]);
        assert_eq!(mapped.feature_types().unwrap().to_vec(), ["Peaks", "Peaks"]);''')


def update_spliceqc(root):
    path = "src/expression/mmap.rs"
    before = """        let n_genes = cache.n_genes;
        let n_cells = cache.n_cells;
        let gene_symbols = cache.genes.clone();
        // The shared cache carries symbols only.
        let gene_ids = vec![String::new(); n_genes];
        let cell_names = cache.barcodes.clone();

        // Compute libsizes once from zero-copy values slice.
        let col_ptr = cache.col_ptr();
        let values = cache.values_u32();
        let mut libsizes = vec![0u64; n_cells];
        for cell in 0..n_cells {
            let s = col_ptr[cell] as usize;
            let e = col_ptr[cell + 1] as usize;
            let mut sum = 0u64;
            for &v in &values[s..e] {
                sum += v as u64;
            }
            libsizes[cell] = sum;
        }"""
    after = """        let types = cache.feature_types().ok_or_else(|| InputError::InvalidSharedCache(
            "spliceqc requires explicit Gene Expression feature types; rebuild the cache with RNA annotations".into(),
        ))?;
        if types.iter().any(|kind| kind != "Gene Expression") {
            return Err(InputError::InvalidSharedCache(
                "spliceqc requires Gene Expression features; select the RNA modality before QC".into(),
            ));
        }
        let n_genes = cache.n_genes();
        let n_cells = cache.n_cells();
        let gene_symbols = cache.genes().to_vec();
        let gene_ids = cache.feature_ids().map_or_else(
            || vec![String::new(); n_genes],
            |ids| ids.to_vec(),
        );
        let cell_names = cache.barcodes().to_vec();
        let libsizes = cache.cell_libsize().map_or_else(
            || cache.col_ptr().windows(2).map(|range| {
                cache.values_u32()[range[0] as usize..range[1] as usize]
                    .iter()
                    .copied()
                    .map(u64::from)
                    .sum()
            }).collect(),
            |sums| sums.to_vec(),
        );"""
    substitute(root, path, before, after)
    path = "tests/pipeline_shared_cache.rs"
    # The original manual fixture writes the previous KORG layout.
    # Exercise the public writer with the new checksummed layout and explicit RNA labels.
    start = "fn write_valid_cache(path: &Path) {"
    end = "#[test]\nfn prefix_detection_prefixed_and_non_prefixed()"
    old_fixtures = (root / path).read_text(encoding="utf-8").split(start, 1)[1].split(end, 1)[0]
    substitute(root, path, start + old_fixtures + end, '''fn write_valid_cache(path: &Path) {
    let genes = ["SNRPC", "SF3A1", "SF3B1", "SRSF1", "HNRNPA1"].map(str::to_owned);
    let barcodes = ["cell1", "cell2"].map(str::to_owned);
    let types = genes.each_ref().map(|_| String::from("Gene Expression"));
    kira_shared_sc_cache::write_shared_cache(
        path,
        &kira_shared_sc_cache::SharedCacheWriteInput {
            genes: &genes, barcodes: &barcodes, col_ptr: &[0, 3, 5],
            row_idx: &[0, 1, 4, 2, 3], values_u32: &[1; 5],
            feature_types: Some(&types), ..Default::default()
        },
    ).unwrap();
}

''' + end)
    substitute(root, path, "use kira_spliceqc::input::shared_cache::crc64_ecma;\n", "")
    for old, new in [
        ("cache.n_genes,", "cache.n_genes(),"),
        ("cache.n_cells,", "cache.n_cells(),"),
        ("cache.nnz,", "cache.nnz(),"),
        ("cache.genes,", "cache.genes().to_vec(),"),
        ("cache.barcodes,", "cache.barcodes().to_vec(),"),
        ('    assert_eq!(matrix.gene_symbol(0), "SNRPC");', '''    assert_eq!(matrix.gene_symbol(0), "SNRPC");
    assert_eq!(matrix.gene_id(0), "");
    assert_eq!(matrix.libsize(0), 3);'''),
    ]:
        substitute(root, path, old, new)
    with (root / path).open("a", encoding="utf-8") as tests:
        tests.write('''
#[test]
fn cache_reads_feature_ids_and_requires_unmixed_rna() {
    use kira_shared_sc_cache::{SharedCacheWriteInput, write_shared_cache};
    let temp = tempdir().unwrap();
    let file = temp.path().join("kira-organelle.bin");
    let genes = ["shared".into(), "shared".into()];
    let ids = ["ENSG00002".into(), "ENSG00001".into()];
    let barcodes = ["A".into(), "B".into()];
    for second_type in [Some("Gene Expression"), Some("Antibody Capture"), None] {
        let feature_types =
            second_type.map(|kind| ["Gene Expression".to_owned(), kind.to_owned()]);
        write_shared_cache(
            &file,
            &SharedCacheWriteInput {
                genes: &genes, feature_ids: Some(&ids),
                feature_types: feature_types.as_ref().map(|labels| labels.as_slice()),
                barcodes: &barcodes, col_ptr: &[0, 2, 3],
                row_idx: &[0, 1, 1], values_u32: &[2, 7, 5],
                ..Default::default()
            },
        ).unwrap();
        let opened = MmapExpressionMatrix::open_shared_cache(&file);
        if second_type == Some("Gene Expression") {
            let matrix = opened.unwrap();
            assert_eq!(matrix.gene_id(0), "ENSG00002");
            assert_eq!(matrix.gene_id(1), "ENSG00001");
            assert_eq!(matrix.count(1, 1), 5);
            assert_eq!(matrix.libsize(0), 9);
            assert_eq!(matrix.libsize(1), 5);
        } else {
            let expected = if second_type.is_none() {
                "requires explicit Gene Expression feature types"
            } else {
                "select the RNA modality"
            };
            assert!(opened.unwrap_err().to_string().contains(expected));
        }
    }
}
''')


def cargo_args(toolchain, patches, offline):
    command = ["cargo", f"+{toolchain}"]
    if offline:
        command += ["--offline"]
    for name, path in patches.items():
        command.extend(["--config", f"patch.crates-io.{name}.path={json.dumps(str(path))}"])
    return command


def verify(args, staged, library, env):
    matrix = staged / "kira-matrix"
    for name in CONSUMERS:
        root = staged / name
        patches = {"kira-shared-sc-cache": library}
        if name == "kira-atac":
            patches["kira-matrix"] = matrix
        cargo = cargo_args(args.toolchain, patches, args.offline)
        flags = ["--no-default-features", "--features", "kira"] if name == "kira-matrix" else []
        subprocess.run([*cargo, "check", "--lib", "--bins", *flags], cwd=root, env=env, check=True)
        subprocess.run([*cargo, "tree", "--locked", "-i", "kira-shared-sc-cache", *flags],
                       cwd=root, env=env, check=True)
        if args.check_only:
            continue
        targets = {
            "kira-matrix": [
                ("interoperability", "upstream_kira_buffers_are_borrowed_and_cache_cli_is_exact"),
                ("interoperability", "expression_cache_public_sum_uses_dense_row_major_mapping"),
                ("interoperability", "expression_cache_preserves_named_axes"),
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
                [*cargo, "test", "--locked", *flags, "--test", target, test, "--", "--exact"],
                cwd=root, env=env, check=True, text=True, stdout=subprocess.PIPE,
            )
            print(result.stdout, end="", flush=True)
            if "1 passed" not in result.stdout:
                raise ValueError(f"{name} did not execute the expected test {test}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--projects", type=Path, required=True,
                        help="directory containing the three downstream git checkouts")
    parser.add_argument("--cache", type=Path, default=Path(__file__).resolve().parents[2],
                        help="unpublished cache checkout, defaulting to this repository")
    parser.add_argument("--target-dir", type=Path, required=True, help="Cargo build directory")
    parser.add_argument("--toolchain", default="1.100.1")
    parser.add_argument("--offline", action="store_true")
    parser.add_argument("--check-only", action="store_true")
    args = parser.parse_args()
    library = args.cache.resolve()
    manifest = tomllib.loads((library / "Cargo.toml").read_text(encoding="utf-8"))
    version = manifest["package"]["version"]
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
        for name, modify in zip(CONSUMERS, (update_matrix, update_atac, update_spliceqc)):
            root = staged / name
            stage(args.projects.resolve() / name, root, version)
            modify(root)
        verify(args, staged, library, env)


if __name__ == "__main__":
    main()
