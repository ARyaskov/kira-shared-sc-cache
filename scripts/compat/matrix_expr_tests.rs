#[cfg(feature = "kira")]
#[test]
fn expression_cache_preserves_ids_display_symbols_and_transform() {
    use kira_matrix::integration::kira_shared_sc_cache::{
        ExprBinWriteInput, ExprCacheMode, ExprTransform, expr_bin::write_expr_bin_with_ids,
    };

    let dir = tempfile::tempdir().unwrap();
    let file = dir.path().join("expr.bin");
    write_expr_bin_with_ids(
        &file,
        &ExprBinWriteInput {
            genes: 2,
            samples: 3,
            values: &[0.5, 1.0, 2.0, 4.0, 8.0, 9.0],
            mode: ExprCacheMode::Cell,
            transform: ExprTransform::LOG1P_CP10K,
            gene_names: Some(&["DUP".into(), "DUP".into()]),
            sample_names: Some(&["S3".into(), "S1".into(), "S2".into()]),
        },
        Some(&["002".into(), "001".into()]),
    )
    .unwrap();

    let cli = |args: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_kira-matrix"))
            .args(args)
            .arg("--input")
            .arg(&file)
            .output()
            .unwrap()
    };
    for (args, expected) in [
        (&["obs"][..], b"\"S3\"\n\"S1\"\n\"S2\"\n".as_slice()),
        (&["var"][..], b"\"002\"\n\"001\"\n".as_slice()),
        (&["var", "--symbols"][..], b"\"DUP\"\n\"DUP\"\n".as_slice()),
    ] {
        let result = cli(args);
        assert!(result.status.success(), "{result:?}");
        assert_eq!(result.stdout, expected);
    }
    let result = cli(&["inspect"]);
    assert!(result.status.success(), "{result:?}");
    let output = String::from_utf8(result.stdout).unwrap();
    for field in [
        "dtype\tF32",
        "mode\tCell",
        "transform_kind\tLogNormalized",
        "scale_factor\t10000",
        "log_base\tNatural",
        "pseudocount\t1",
    ] {
        assert!(
            output.lines().any(|line| line == field),
            "{field}: {output}"
        );
    }

    let ids = dir.path().join("ids.txt");
    for (contents, valid) in [("002\n001\n", true), ("001\n002\n", false)] {
        fs::write(&ids, contents).unwrap();
        let result = cli(&["shape", "--feature-ids", ids.to_str().unwrap()]);
        assert_eq!(result.status.success(), valid, "{result:?}");
    }
}

#[cfg(feature = "kira")]
#[test]
fn exact_expression_cache_dispatch_and_checked_sums() {
    use kira_matrix::integration::kira_shared_sc_cache::{
        ExprCacheMode,
        expr_bin::counts::{ExprCountsWriteInput, write_expr_counts_with_ids},
    };

    let dir = tempfile::tempdir().unwrap();
    let file = dir.path().join("expr.bin");
    let write = |values| {
        write_expr_counts_with_ids(
            &file,
            &ExprCountsWriteInput {
                genes: 2,
                samples: 3,
                values,
                mode: ExprCacheMode::Sample,
                gene_names: Some(&["DUP".into(), "DUP".into()]),
                sample_names: Some(&["A".into(), "B".into(), "C".into()]),
            },
            Some(&["ID-1".into(), "ID-2".into()]),
        )
        .unwrap();
    };
    let cli = |args: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_kira-matrix"))
            .args(args)
            .arg("--input")
            .arg(&file)
            .output()
            .unwrap()
    };
    write(&[16_777_217, 1, 9_007_199_254_740_993, 4, 5, 6]);
    for (args, expected) in [
        (&["shape"][..], b"2\t3\n".as_slice()),
        (&["var"][..], b"\"ID-1\"\n\"ID-2\"\n".as_slice()),
        (&["obs"][..], b"\"A\"\n\"B\"\n\"C\"\n".as_slice()),
        (&["validate"][..], b"valid\n".as_slice()),
        (&["sum"][..], b"9007199271518226\n".as_slice()),
        (
            &["sum", "--axis", "rows"][..],
            b"9007199271518211\n15\n".as_slice(),
        ),
        (
            &["sum", "--axis", "columns"][..],
            b"16777221\n6\n9007199254740999\n".as_slice(),
        ),
    ] {
        let result = cli(args);
        assert!(result.status.success(), "{result:?}");
        assert_eq!(result.stdout, expected, "{args:?}");
    }
    let result = cli(&["inspect"]);
    assert!(result.status.success(), "{result:?}");
    let output = String::from_utf8(result.stdout).unwrap();
    assert!(output.lines().any(|line| line == "dtype\tU64"), "{output}");
    assert!(
        output
            .lines()
            .any(|line| line == "transform_kind\tRawCounts"),
        "{output}"
    );

    write(&[u64::MAX, 1, 0, 1, 0, 0]);
    for args in [
        &["sum"][..],
        &["sum", "--axis", "rows"],
        &["sum", "--axis", "columns"],
    ] {
        let result = cli(args);
        assert!(!result.status.success(), "{result:?}");
        assert!(
            String::from_utf8_lossy(&result.stderr).contains("integer addition"),
            "{result:?}"
        );
    }
}
