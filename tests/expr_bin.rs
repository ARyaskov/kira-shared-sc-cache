//! Round-trip, legacy and corruption tests for the expression cache.

use std::fs::File;
use std::io::Write;

mod common;
use common::TempPath;
use common::{mmap_expr_bin, mmap_expr_bin_with};

use kira_shared_sc_cache::{
    ExprBinError, ExprBinWriteInput, ExprCacheMode, ExprTransform, ExprTransformKind, LogBase,
    crc64_ecma, write_expr_bin, write_expr_bin_with_metadata, write_expr_bin_with_mode,
};

use kira_shared_sc_cache::expr_bin::ExprOpenMode;

const HEADER_LEN: usize = 128;

fn temp_file(label: &str) -> TempPath {
    TempPath::file("kira_shared_expr", label)
}

/// Recompute data_crc64 and header_crc64 after patching a v1 file in place.
fn resign(bytes: &mut [u8]) {
    let data_crc = crc64_ecma(&bytes[HEADER_LEN..]);
    bytes[96..104].copy_from_slice(&data_crc.to_le_bytes());
    bytes[104..112].fill(0);
    let header_crc = crc64_ecma(&bytes[..HEADER_LEN]);
    bytes[104..112].copy_from_slice(&header_crc.to_le_bytes());
}

fn write_legacy_v1(path: &std::path::Path, genes: u32, samples: u32, values: &[f32]) {
    let mut file = File::create(path).unwrap();
    file.write_all(b"KIRAMTX\0").unwrap();
    file.write_all(&1u32.to_le_bytes()).unwrap();
    file.write_all(&genes.to_le_bytes()).unwrap();
    file.write_all(&samples.to_le_bytes()).unwrap();
    file.write_all(&1u32.to_le_bytes()).unwrap(); // mode = Sample
    for v in values {
        file.write_all(&v.to_le_bytes()).unwrap();
    }
}

#[test]
fn roundtrip_simple_writer_keeps_unknown_mode() {
    let path = temp_file("simple_api");
    let values: Vec<f32> = (0..6).map(|i| i as f32 * 0.5).collect();
    write_expr_bin(&path, 2, 3, &values).expect("write");

    let view = mmap_expr_bin(&path).expect("mmap");
    assert_eq!(view.version(), 1);
    assert_eq!(view.genes(), 2);
    assert_eq!(view.samples(), 3);
    assert_eq!(view.mode(), ExprCacheMode::Unknown);
    assert_eq!(view.transform(), ExprTransform::UNKNOWN);
    assert!(view.gene_names().is_none());
    assert!(view.sample_names().is_none());
    assert!(view.data_crc64().is_some());
    assert_eq!(view.values(), values.as_slice());
    assert_eq!(view.get(0, 0), 0.0);
    assert_eq!(view.get(1, 2), 2.5);
}

#[test]
fn roundtrip_each_mode() {
    for mode in [
        ExprCacheMode::Sample,
        ExprCacheMode::Cluster,
        ExprCacheMode::Cell,
    ] {
        let path = temp_file(&format!("mode_{mode:?}"));
        let values = vec![1.0, 2.0, 3.0, 4.0];
        write_expr_bin_with_mode(&path, 2, 2, &values, mode).expect("write");
        let view = mmap_expr_bin(&path).expect("mmap");
        assert_eq!(view.mode(), mode);
        assert_eq!(view.values(), values.as_slice());
    }
}

#[test]
fn roundtrip_with_transform_and_names() {
    let path = temp_file("meta");
    let values = vec![0.0f32, 1.5, 2.25, 0.75, 3.0, 0.5];
    let gene_names = vec!["MT-ND1".to_string(), "ATP5F1A".to_string()];
    let sample_names = vec!["S1".to_string(), "S2".to_string(), "S3".to_string()];
    write_expr_bin_with_metadata(
        &path,
        &ExprBinWriteInput {
            genes: 2,
            samples: 3,
            values: &values,
            mode: ExprCacheMode::Sample,
            transform: ExprTransform::LOG1P_CP10K,
            gene_names: Some(&gene_names),
            sample_names: Some(&sample_names),
        },
    )
    .expect("write");

    let view = mmap_expr_bin(&path).expect("mmap");
    assert_eq!(view.transform(), ExprTransform::LOG1P_CP10K);
    assert_eq!(view.transform().kind, ExprTransformKind::LogNormalized);
    assert_eq!(view.transform().log_base, LogBase::Natural);
    assert_eq!(
        view.gene_names().map(|t| t.to_vec()),
        Some(gene_names.clone())
    );
    assert_eq!(
        view.sample_names().map(|t| t.to_vec()),
        Some(sample_names.clone())
    );
    assert_eq!(&view.sample_names().unwrap()[2], "S3");
    assert_eq!(view.values(), values.as_slice());
    assert_eq!(view.get(1, 1), 3.0);

    // Only sample names, no gene names: layout must still be canonical.
    write_expr_bin_with_metadata(
        &path,
        &ExprBinWriteInput {
            genes: 2,
            samples: 3,
            values: &values,
            sample_names: Some(&sample_names),
            ..Default::default()
        },
    )
    .expect("write");
    let view = mmap_expr_bin(&path).expect("mmap");
    assert!(view.gene_names().is_none());
    assert_eq!(view.sample_names().map(|t| t.to_vec()), Some(sample_names));
}

#[test]
fn rejects_legacy_version_1_files_regardless_of_length() {
    let path = temp_file("legacy_v1");
    for samples in [2, 40] {
        let values = vec![1.0; samples];
        write_legacy_v1(&path, 1, samples as u32, &values);
        for policy in [ExprOpenMode::Strict, ExprOpenMode::Trusted] {
            assert!(mmap_expr_bin_with(&path, policy).is_err());
        }
    }
}

#[test]
fn rejects_inconsistent_transform_on_write() {
    let path = temp_file("bad_transform");
    let bad = [
        ExprTransform {
            kind: ExprTransformKind::LogNormalized,
            scale_factor: 1e4,
            pseudocount: 1.0,
            log_base: LogBase::None,
        },
        ExprTransform {
            kind: ExprTransformKind::RawCounts,
            scale_factor: 1e4,
            ..ExprTransform::RAW_COUNTS
        },
        ExprTransform {
            scale_factor: f32::NAN,
            ..ExprTransform::LOG1P_CPM
        },
        ExprTransform {
            kind: ExprTransformKind::SizeFactorNormalized,
            scale_factor: 1e6,
            pseudocount: 1.0,
            log_base: LogBase::None,
        },
    ];
    for transform in bad {
        let res = write_expr_bin_with_metadata(
            &path,
            &ExprBinWriteInput {
                genes: 1,
                samples: 1,
                values: &[1.0],
                transform,
                ..Default::default()
            },
        );
        assert!(
            matches!(res, Err(ExprBinError::Format { .. })),
            "{transform:?} must be rejected"
        );
    }
    assert!(!path.exists());
}

#[test]
fn rejects_non_finite_values_and_bad_names_on_write() {
    let path = temp_file("bad_values");
    let nan = write_expr_bin(&path, 1, 2, &[1.0, f32::NAN]);
    assert!(matches!(nan, Err(ExprBinError::Format { .. })));

    let names = vec!["a".to_string()];
    let short = write_expr_bin_with_metadata(
        &path,
        &ExprBinWriteInput {
            genes: 2,
            samples: 1,
            values: &[1.0, 2.0],
            gene_names: Some(&names),
            ..Default::default()
        },
    );
    assert!(matches!(short, Err(ExprBinError::Format { .. })));

    let dup = vec!["s".to_string(), "s".to_string()];
    let dup_res = write_expr_bin_with_metadata(
        &path,
        &ExprBinWriteInput {
            genes: 1,
            samples: 2,
            values: &[1.0, 2.0],
            sample_names: Some(&dup),
            ..Default::default()
        },
    );
    assert!(matches!(dup_res, Err(ExprBinError::Format { .. })));
    assert!(!path.exists());
}

#[test]
fn rejects_dimensions_beyond_u32() {
    let path = temp_file("u32");
    let res = write_expr_bin(&path, 1usize << 33, 0, &[]);
    match res {
        Err(ExprBinError::Format { message, .. }) => {
            assert!(message.contains("u32"), "unexpected: {message}");
        }
        other => panic!("expected Format error, got {other:?}"),
    }
    assert!(!path.exists());
}

#[test]
fn size_mismatch_at_write() {
    let path = temp_file("size_w");
    // Declared dims 3x3 but values has 4 entries.
    let err = write_expr_bin(&path, 3, 3, &[1.0, 2.0, 3.0, 4.0]).unwrap_err();
    assert!(matches!(err, ExprBinError::SizeMismatch { .. }));
}

#[test]
fn truncated_file_is_detected() {
    let path = temp_file("trunc");
    let mut file = File::create(&path).unwrap();
    file.write_all(&[0u8; 8]).unwrap();
    drop(file);

    let err = mmap_expr_bin(&path).unwrap_err();
    assert!(matches!(err, ExprBinError::Truncated { .. }));
}

#[test]
fn invalid_magic_is_rejected() {
    let path = temp_file("magic");
    let mut file = File::create(&path).unwrap();
    file.write_all(b"BADMAGIC").unwrap();
    file.write_all(&[0u8; 16]).unwrap();
    drop(file);

    let err = mmap_expr_bin(&path).unwrap_err();
    assert!(matches!(err, ExprBinError::InvalidMagic { .. }));
}

#[test]
fn unsupported_version_is_rejected() {
    let path = temp_file("ver");
    let mut file = File::create(&path).unwrap();
    file.write_all(b"KIRAMTX\0").unwrap();
    file.write_all(&99u32.to_le_bytes()).unwrap();
    file.write_all(&[0u8; 12]).unwrap();
    drop(file);

    let err = mmap_expr_bin(&path).unwrap_err();
    assert!(matches!(
        err,
        ExprBinError::UnsupportedVersion { version: 99, .. }
    ));
}

#[test]
fn signed_obsolete_versions_and_unknown_flags_are_rejected() {
    let path = temp_file("obsolete");
    write_expr_bin(&path, 1, 2, &[1.0, 2.0]).unwrap();
    let original = std::fs::read(&path).unwrap();
    for version in [2u32, 3] {
        let mut bytes = original.clone();
        bytes[8..12].copy_from_slice(&version.to_le_bytes());
        resign(&mut bytes);
        std::fs::write(&path, &bytes).unwrap();
        for policy in [ExprOpenMode::Strict, ExprOpenMode::Trusted] {
            assert!(matches!(
                mmap_expr_bin_with(&path, policy),
                Err(ExprBinError::UnsupportedVersion { version: actual, .. }) if actual == version
            ));
        }
    }

    for flags in [4u32, 1 << 10] {
        let mut bytes = original.clone();
        bytes[20..24].copy_from_slice(&flags.to_le_bytes());
        resign(&mut bytes);
        std::fs::write(&path, &bytes).unwrap();
        for policy in [ExprOpenMode::Strict, ExprOpenMode::Trusted] {
            let err = mmap_expr_bin_with(&path, policy).unwrap_err();
            assert!(
                err.to_string()
                    .contains(if flags == 4 { "mode" } else { "flag bits" })
            );
        }
    }
}

#[test]
fn corrupted_payload_and_header_are_rejected() {
    let path = temp_file("crc");
    write_expr_bin(&path, 1, 2, &[1.0, 2.0]).expect("write");
    let original = std::fs::read(&path).unwrap();

    // Payload corruption without re-signing: data_crc64 mismatch.
    let mut bytes = original.clone();
    let last = bytes.len() - 4;
    bytes[last..].copy_from_slice(&5.0f32.to_le_bytes());
    std::fs::write(&path, &bytes).unwrap();
    match mmap_expr_bin(&path) {
        Err(ExprBinError::Format { message, .. }) => {
            assert!(message.contains("data_crc64"), "unexpected: {message}");
        }
        other => panic!("expected Format error, got {other:?}"),
    }

    // Header field corruption: header_crc64 mismatch.
    let mut bytes = original.clone();
    bytes[24..28].copy_from_slice(&1u32.to_le_bytes());
    std::fs::write(&path, &bytes).unwrap();
    match mmap_expr_bin(&path) {
        Err(ExprBinError::Format { message, .. }) => {
            assert!(message.contains("header_crc64"), "unexpected: {message}");
        }
        other => panic!("expected Format error, got {other:?}"),
    }

    // Re-signed NaN payload: rejected by the finiteness check.
    let mut bytes = original.clone();
    bytes[last..].copy_from_slice(&f32::NAN.to_le_bytes());
    resign(&mut bytes);
    std::fs::write(&path, &bytes).unwrap();
    match mmap_expr_bin(&path) {
        Err(ExprBinError::Format { message, .. }) => {
            assert!(message.contains("finite"), "unexpected: {message}");
        }
        other => panic!("expected Format error, got {other:?}"),
    }

    // Re-signed inconsistent transform: rejected by descriptor validation.
    let mut bytes = original;
    bytes[24..28].copy_from_slice(&3u32.to_le_bytes()); // LogNormalized, log_base None
    resign(&mut bytes);
    std::fs::write(&path, &bytes).unwrap();
    match mmap_expr_bin(&path) {
        Err(ExprBinError::Format { message, .. }) => {
            assert!(message.contains("log_base"), "unexpected: {message}");
        }
        other => panic!("expected Format error, got {other:?}"),
    }
}

/// Golden fingerprint of a fully populated v1 file; see the organelle test.
#[test]
fn golden_bytes_are_deterministic() {
    const GOLDEN_LEN: usize = 282;
    const GOLDEN_CRC64: u64 = 0xe468_cab8_6abb_28bf;

    let write = |path: &std::path::Path| {
        let gene_names = vec!["MT-ND1".to_string(), "ATP5F1A".to_string()];
        let sample_names = vec!["S1".to_string(), "S2".to_string(), "S3".to_string()];
        write_expr_bin_with_metadata(
            path,
            &ExprBinWriteInput {
                genes: 2,
                samples: 3,
                values: &[0.0, 1.5, 2.25, 0.75, 3.0, 0.5],
                mode: ExprCacheMode::Sample,
                transform: ExprTransform::LOG1P_CP10K,
                gene_names: Some(&gene_names),
                sample_names: Some(&sample_names),
            },
        )
        .expect("write");
        std::fs::read(path).unwrap()
    };
    let a = write(&temp_file("golden_a"));
    let b = write(&temp_file("golden_b"));
    assert_eq!(a, b, "two writes of the same input must be byte-identical");
    assert_eq!(
        (a.len(), crc64_ecma(&a)),
        (GOLDEN_LEN, GOLDEN_CRC64),
        "on-disk bytes changed: len={} crc64={:#018x}",
        a.len(),
        crc64_ecma(&a)
    );
}

#[test]
fn spliceqc_scratch_format_has_a_specific_diagnostic() {
    let file = temp_file("spliceqc");
    let mut bytes = [0; 32];
    bytes[..8].copy_from_slice(b"KIRAEXP1");
    std::fs::write(&file, bytes).unwrap();
    let message = mmap_expr_bin(&file).unwrap_err().to_string();
    assert!(message.contains("KIRAEXP1") && message.contains("KIRAMTX"));
}

#[test]
fn log_bounds_apply_on_write_and_strict_read_including_resigned_files() {
    let path = temp_file("log_range");
    let write = |v, transform| {
        write_expr_bin_with_metadata(
            &path,
            &ExprBinWriteInput {
                genes: 1,
                samples: 1,
                values: &[v],
                transform,
                ..Default::default()
            },
        )
    };
    for (transform, upper) in [
        (ExprTransform::LOG1P_CP10K, 10001_f32.ln()),
        (ExprTransform::LOG1P_CPM, 1000001_f32.ln()),
    ] {
        write(0., transform).unwrap();
        write(upper.next_up(), transform).unwrap();
        let bytes = std::fs::read(&path).unwrap();
        for bad in [-1., -f32::MIN_POSITIVE, upper + 0.001, 20.] {
            assert!(write(bad, transform).is_err());
            assert_eq!(std::fs::read(&path).unwrap(), bytes);
            let mut invalid = bytes.clone();
            invalid[128..132].copy_from_slice(&bad.to_le_bytes());
            resign(&mut invalid);
            std::fs::write(&path, invalid).unwrap();
            assert!(mmap_expr_bin(&path).is_err());
            std::fs::write(&path, &bytes).unwrap();
        }
    }
    for (log_base, p) in [(LogBase::Log2, 0.5), (LogBase::Log10, 0.1)] {
        let t = ExprTransform {
            log_base,
            pseudocount: p,
            scale_factor: 0.,
            ..ExprTransform::LOG1P_CP10K
        };
        write(-1., t).unwrap();
        write(20., t).unwrap();
        assert!(write(-1.1, t).is_err());
        write(
            -12.,
            ExprTransform {
                pseudocount: 0.,
                ..t
            },
        )
        .unwrap();
    }
}
