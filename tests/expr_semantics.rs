//! Public expression cache contracts for observed and estimated counts.

mod common;
use common::{mmap_expr_bin, mmap_expr_bin_with, mmap_expr_counts, mmap_expr_counts_with};
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};

use kira_shared_sc_cache::expr_bin::ExprOpenMode;
use kira_shared_sc_cache::expr_bin::counts::{ExprCountsWriteInput, write_expr_counts};
use kira_shared_sc_cache::{
    ExprBinError, ExprBinWriteInput, ExprCacheMode, ExprTransform, ExprTransformKind, crc64_ecma,
    write_expr_bin, write_expr_bin_with_metadata,
};

struct Scratch(PathBuf);

impl Scratch {
    fn new() -> Self {
        static NEXT: AtomicUsize = AtomicUsize::new(0);
        let directory = std::env::temp_dir().join(format!(
            "kira-expr-semantics-{}-{}",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed),
        ));
        fs::create_dir(&directory).unwrap();
        Self(directory)
    }

    fn file(&self) -> PathBuf {
        self.0.join("expression.bin")
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn write_float(path: &Path, value: f32, transform: ExprTransform) -> Result<(), ExprBinError> {
    write_expr_bin_with_metadata(
        path,
        &ExprBinWriteInput {
            genes: 1,
            samples: 1,
            values: &[value],
            transform,
            ..Default::default()
        },
    )
}

#[test]
fn observed_counts_and_estimates_have_distinct_domains() {
    let scratch = Scratch::new();
    let path = scratch.file();
    write_float(&path, 0.0, ExprTransform::RAW_COUNTS).unwrap();
    let original = fs::read(&path).unwrap();
    for invalid in [-1.0, 1.5, 16_777_218.0, f32::NAN] {
        assert!(matches!(
            write_float(&path, invalid, ExprTransform::RAW_COUNTS),
            Err(ExprBinError::Format { .. })
        ));
        assert_eq!(fs::read(&path).unwrap(), original);
    }

    write_float(&path, 16_777_216.0, ExprTransform::RAW_COUNTS).unwrap();
    assert_eq!(mmap_expr_bin(&path).unwrap().get(0, 0), 16_777_216.0);
    write_float(&path, 1.5, ExprTransform::ESTIMATED_COUNTS).unwrap();
    let view = mmap_expr_bin(&path).unwrap();
    assert_eq!(view.get(0, 0), 1.5);
    assert_eq!(view.transform(), ExprTransform::ESTIMATED_COUNTS);
    let normalized = ExprTransform {
        kind: ExprTransformKind::SizeFactorNormalized,
        scale_factor: 10_000.0,
        ..ExprTransform::UNKNOWN
    };
    assert!(write_float(&path, -1.5, normalized).is_err());
    assert!(write_float(&path, -1.5, ExprTransform::ESTIMATED_COUNTS).is_err());
    write_float(&path, 1.5, normalized).unwrap();

    let scaled = ExprTransform {
        kind: ExprTransformKind::Scaled,
        ..ExprTransform::UNKNOWN
    };
    write_float(&path, -1.5, scaled).unwrap();
    assert_eq!(mmap_expr_bin(&path).unwrap().get(0, 0), -1.5);
}

#[test]
fn reader_enforces_raw_count_semantics_even_with_valid_checksums() {
    let scratch = Scratch::new();
    let path = scratch.file();
    write_float(&path, 1.5, ExprTransform::ESTIMATED_COUNTS).unwrap();
    let mut data = fs::read(&path).unwrap();
    data[24..28].copy_from_slice(&(ExprTransformKind::RawCounts as u32).to_le_bytes());
    data[104..112].fill(0);
    let checksum = crc64_ecma(&data[..128]);
    data[104..112].copy_from_slice(&checksum.to_le_bytes());
    fs::write(&path, data).unwrap();

    let Err(ExprBinError::Format { message, .. }) = mmap_expr_bin(&path) else {
        panic!("expected semantic format error");
    };
    assert!(message.contains("raw counts"));
}

#[test]
fn precise_integer_counts_preserve_axis_order_and_maximum_value() {
    let scratch = Scratch::new();
    let path = scratch.file();
    let genes = ["ENS0001".to_owned(), "ENS0002".to_owned()];
    let samples = ["001".to_owned(), "002".to_owned(), "003".to_owned()];
    let values = [0, 16_777_217, u64::MAX, 47, (1 << 53) + 1, 3];
    let input = ExprCountsWriteInput {
        genes: genes.len(),
        samples: samples.len(),
        values: &values,
        mode: ExprCacheMode::Sample,
        gene_names: Some(&genes),
        sample_names: Some(&samples),
    };
    write_expr_counts(&path, &input).unwrap();
    assert!(matches!(
        mmap_expr_bin(&path),
        Err(ExprBinError::Format { message, .. }) if message.contains("found u64 counts")
    ));

    let view = mmap_expr_counts(&path).unwrap();
    assert_eq!((view.genes(), view.samples()), (2, 3));
    assert_eq!(view.mode(), ExprCacheMode::Sample);
    assert_eq!(view.values(), values);
    assert_eq!(view.gene_names().unwrap().to_vec(), genes);
    assert_eq!(view.sample_names().unwrap().to_vec(), samples);
    assert_eq!(view.get(1, 1), Some((1 << 53) + 1));
    assert_eq!(view.get(0, 2), Some(u64::MAX));
    assert_eq!(view.get(2, 0), None);
    drop(view);

    let mut encoded = fs::read(&path).unwrap();
    assert_eq!(&encoded[8..12], &1u32.to_le_bytes());
    assert_eq!(&encoded[20..24], &(1u32 | (1 << 9)).to_le_bytes());
    assert_eq!(&encoded[136..144], &16_777_217_u64.to_le_bytes());
    encoded[136] ^= 1;
    fs::write(&path, encoded).unwrap();
    let Err(ExprBinError::Format { message, .. }) = mmap_expr_counts(&path) else {
        panic!("expected payload integrity error");
    };
    assert!(message.contains("data_crc64 mismatch"));
}

#[test]
fn typed_readers_discriminate_empty_matrices_in_both_policies() {
    let scratch = Scratch::new();
    let path = scratch.file();

    write_expr_bin(&path, 0, 3, &[]).unwrap();
    let float_bytes = fs::read(&path).unwrap();
    assert_eq!(&float_bytes[8..12], &1u32.to_le_bytes());
    assert_eq!(&float_bytes[20..24], &0u32.to_le_bytes());
    for policy in [ExprOpenMode::Strict, ExprOpenMode::Trusted] {
        assert!(
            mmap_expr_bin_with(&path, policy)
                .unwrap()
                .values()
                .is_empty()
        );
        let error = mmap_expr_counts_with(&path, policy).unwrap_err();
        assert!(error.to_string().contains("found f32 expression values"));
    }

    write_expr_counts(
        &path,
        &ExprCountsWriteInput {
            samples: 3,
            ..Default::default()
        },
    )
    .unwrap();
    let count_bytes = fs::read(&path).unwrap();
    assert_eq!(float_bytes.len(), count_bytes.len());
    assert_eq!(&count_bytes[8..12], &1u32.to_le_bytes());
    assert_eq!(&count_bytes[20..24], &(1u32 << 9).to_le_bytes());
    for policy in [ExprOpenMode::Strict, ExprOpenMode::Trusted] {
        assert!(
            mmap_expr_counts_with(&path, policy)
                .unwrap()
                .values()
                .is_empty()
        );
        let error = mmap_expr_bin_with(&path, policy).unwrap_err();
        assert!(error.to_string().contains("found u64 counts"));
    }
}
