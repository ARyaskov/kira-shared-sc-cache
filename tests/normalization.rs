//! Normalization checks through the writer and strict snapshot reader.

mod common;

use std::fs;

use common::TempPath;
use kira_shared_sc_cache::expr_bin::{ExprBinMmap, NormalizationError};
use kira_shared_sc_cache::{
    ExprBinWriteInput, ExprTransform, ExprTransformKind, LogBase, crc64_ecma,
    read_expr_bin_snapshot, write_expr_bin_with_metadata,
};

const LINEAR_CP10K: ExprTransform = ExprTransform {
    kind: ExprTransformKind::SizeFactorNormalized,
    scale_factor: 10_000.0,
    ..ExprTransform::UNKNOWN
};

fn snapshot(genes: usize, samples: usize, values: &[f32], transform: ExprTransform) -> ExprBinMmap {
    let path = TempPath::file("normalization", "columns");
    write_expr_bin_with_metadata(
        &path,
        &ExprBinWriteInput {
            genes,
            samples,
            values,
            transform,
            ..Default::default()
        },
    )
    .unwrap();
    read_expr_bin_snapshot(&path).unwrap()
}

#[test]
fn fixed_linear_target_is_enforced_on_write_and_strict_read() {
    let path = TempPath::file("normalization", "linear_domain");
    let valid = LINEAR_CP10K.scale_factor.next_up();
    let mut input = ExprBinWriteInput {
        genes: 1,
        samples: 1,
        values: &[valid],
        transform: LINEAR_CP10K,
        ..Default::default()
    };
    write_expr_bin_with_metadata(&path, &input).unwrap();
    let view = read_expr_bin_snapshot(&path).unwrap();
    assert_eq!(view.values(), &[valid]);
    view.validate_normalized_columns().unwrap();

    input.values = &[20_000.0];
    assert!(write_expr_bin_with_metadata(&path, &input).is_err());
    let mut bytes = fs::read(&path).unwrap();
    bytes[128..132].copy_from_slice(&input.values[0].to_le_bytes());
    // Recompute both checksums so content validation must detect the error.
    let data_crc = crc64_ecma(&bytes[128..]);
    bytes[96..104].copy_from_slice(&data_crc.to_le_bytes());
    bytes[104..112].fill(0);
    let header_crc = crc64_ecma(&bytes[..128]);
    bytes[104..112].copy_from_slice(&header_crc.to_le_bytes());
    fs::write(&path, bytes).unwrap();
    let error = read_expr_bin_snapshot(&path).unwrap_err();
    assert!(
        error
            .to_string()
            .contains("outside the declared transform range"),
        "{error}"
    );
}

#[test]
fn variable_size_factors_and_estimates_do_not_declare_a_column_target() {
    for transform in [
        ExprTransform {
            scale_factor: 0.0,
            ..LINEAR_CP10K
        },
        ExprTransform::ESTIMATED_COUNTS,
        ExprTransform {
            scale_factor: 0.0,
            ..ExprTransform::LOG1P_CP10K
        },
    ] {
        let view = snapshot(1, 1, &[20_000.0], transform);
        assert!(matches!(
            view.validate_normalized_columns(),
            Err(NormalizationError::NoFixedTarget)
        ));
    }
}

#[test]
fn column_check_is_opt_in_and_respects_row_major_layout() {
    let view = snapshot(
        2,
        3,
        &[0.0, 6_000.0, 2_000.0, 0.0, 5_000.0, 3_000.0],
        LINEAR_CP10K,
    );
    let error = view.validate_normalized_columns().unwrap_err();
    assert!(matches!(
        error,
        NormalizationError::ColumnExceedsTarget { column: 1, lower_sum, .. }
            if lower_sum > 10_999.0
    ));
    snapshot(
        2,
        3,
        &[0.0, 6_000.0, 2_000.0, 0.0, 4_000.0, 3_000.0],
        LINEAR_CP10K,
    )
    .validate_normalized_columns()
    .unwrap();
    snapshot(0, 3, &[], LINEAR_CP10K)
        .validate_normalized_columns()
        .unwrap();
}

#[test]
fn log_column_check_inverts_all_bases_and_pseudocounts() {
    for (log_base, log) in [
        (LogBase::Natural, f64::ln as fn(f64) -> f64),
        (LogBase::Log2, f64::log2),
        (LogBase::Log10, f64::log10),
    ] {
        for pseudocount in [0.0_f32, 0.25, 1.0, 512.0] {
            let transform = ExprTransform {
                log_base,
                pseudocount,
                ..ExprTransform::LOG1P_CP10K
            };
            let encode = |value| log(value + f64::from(pseudocount)) as f32;
            snapshot(2, 1, &[encode(2_500.0), encode(7_500.0)], transform)
                .validate_normalized_columns()
                .unwrap();
            let bad = snapshot(2, 1, &[encode(6_000.0), encode(6_000.0)], transform);
            assert!(matches!(
                bad.validate_normalized_columns(),
                Err(NormalizationError::ColumnExceedsTarget { column: 0, .. })
            ));
            if pseudocount > 0.0 {
                snapshot(2, 1, &[encode(0.0), encode(0.0)], transform)
                    .validate_normalized_columns()
                    .unwrap();
            }
        }
    }
}
