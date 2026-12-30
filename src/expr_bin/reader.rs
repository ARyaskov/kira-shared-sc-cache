use super::*;

/// Map and fully validate an `expr.bin` file (version 1 or 2).
pub fn mmap_expr_bin(path: &Path) -> Result<ExprBinMmap, ExprBinError> {
    mmap_expr_bin_with(path, ExprOpenMode::Strict)
}
/// Policy for modern expression files. Legacy files always receive full validation.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum ExprOpenMode {
    /// Verify all values, identities and the payload checksum.
    #[default]
    Strict,
    /// Check structure and header only. Use only with immutable, previously verified input.
    Trusted,
}
/// Map with an explicit validation policy. Keep the underlying file immutable.
pub fn mmap_expr_bin_with(path: &Path, policy: ExprOpenMode) -> Result<ExprBinMmap, ExprBinError> {
    let mmap = map_dense_file(path)?;
    match read_u32(&mmap, 8) {
        1 => open_v1(path, mmap),
        VERSION => open_modern(path, mmap, VERSION, policy),
        version => Err(ExprBinError::UnsupportedVersion {
            path: path.to_path_buf(),
            version,
        }),
    }
}

pub(super) fn map_dense_file(path: &Path) -> Result<Mmap, ExprBinError> {
    let io = |source| ExprBinError::Io {
        path: path.to_path_buf(),
        source,
    };
    let file = File::open(path).map_err(io)?;
    let metadata = file.metadata().map_err(io)?;
    if metadata.len() < HEADER_LEN_V1 as u64 {
        return Err(ExprBinError::Truncated {
            path: path.to_path_buf(),
        });
    }

    // SAFETY: read-only mapping; producers replace the file atomically.
    let mmap = unsafe { Mmap::map(&file).map_err(io)? };
    #[cfg(unix)]
    {
        let _ = mmap.advise(memmap2::Advice::Sequential);
    }

    if &mmap[..8] == b"KIRAEXP1" {
        return Err(format_error(
            path,
            "KIRAEXP1 is a sparse kira-spliceqc scratch file, expected a dense KIRAMTX cache",
        ));
    }
    if &mmap[..8] != MAGIC {
        return Err(ExprBinError::InvalidMagic {
            path: path.to_path_buf(),
        });
    }
    Ok(mmap)
}

/// Legacy layout: 24-byte header followed directly by the values; no
/// checksum, no transform, no names.
fn open_v1(path: &Path, mmap: Mmap) -> Result<ExprBinMmap, ExprBinError> {
    let header = &mmap[..HEADER_LEN_V1];
    let genes = read_u32(header, 12) as usize;
    let samples = read_u32(header, 16) as usize;
    let flags = read_u32(header, 20);
    let mode = ExprCacheMode::from_flags(flags).unwrap_or(ExprCacheMode::Unknown);

    let values_len = genes
        .checked_mul(samples)
        .ok_or_else(|| ExprBinError::SizeMismatch {
            path: path.to_path_buf(),
            expected: usize::MAX,
            actual: mmap.len(),
        })?;
    let expected_bytes = values_len
        .checked_mul(4)
        .and_then(|size| HEADER_LEN_V1.checked_add(size))
        .ok_or_else(|| format_error(path, "legacy expression layout overflows usize"))?;
    if expected_bytes != mmap.len() {
        return Err(ExprBinError::SizeMismatch {
            path: path.to_path_buf(),
            expected: expected_bytes,
            actual: mmap.len(),
        });
    }

    // SAFETY: the legacy header is aligned and the exact element count was checked.
    let values = unsafe { section_slice::<f32>(&mmap, &(HEADER_LEN_V1..expected_bytes)) };
    validate_finite(path, values)?;
    Ok(ExprBinMmap {
        mmap,
        version: 1,
        validation: crate::organelle_bin::ValidationStatus {
            checksum_verified: false,
            content_verified: true,
        },
        genes,
        samples,
        mode,
        transform: ExprTransform::UNKNOWN,
        values_range: HEADER_LEN_V1..expected_bytes,
        gene_names_table: None,
        sample_names_table: None,
        feature_ids_table: None,
        data_crc64: None,
    })
}

pub(super) fn open_modern(
    path: &Path,
    mmap: Mmap,
    version: u32,
    policy: ExprOpenMode,
) -> Result<ExprBinMmap, ExprBinError> {
    if mmap.len() < HEADER_LEN_V2 {
        return Err(ExprBinError::Truncated {
            path: path.to_path_buf(),
        });
    }
    let header = &mmap[..HEADER_LEN_V2];

    let expected_header_crc = read_u64(header, 104);
    let mut signed = [0u8; HEADER_LEN_V2];
    signed.copy_from_slice(header);
    signed[104..112].fill(0);
    if crc64_ecma(&signed) != expected_header_crc {
        return Err(format_error(path, "header_crc64 mismatch"));
    }
    if read_u32(header, 20) & HAS_IDS == 0 && header[112..].iter().any(|&b| b != 0) {
        return Err(format_error(path, "reserved header bytes must be zero"));
    }

    let genes = read_u32(header, 12) as usize;
    let samples = read_u32(header, 16) as usize;
    let flags = read_u32(header, 20);
    if flags & !(MODE_MASK | HAS_IDS) != 0 {
        return Err(format_error(path, "unknown flag bits set"));
    }
    let mode = ExprCacheMode::from_flags(flags)
        .ok_or_else(|| format_error(path, "unknown expression cache mode"))?;
    let transform = ExprTransform {
        kind: ExprTransformKind::from_u32(read_u32(header, 24))
            .ok_or_else(|| format_error(path, "unknown transform kind"))?,
        log_base: LogBase::from_u32(read_u32(header, 28))
            .ok_or_else(|| format_error(path, "unknown log base"))?,
        scale_factor: read_f32(header, 32),
        pseudocount: read_f32(header, 36),
    };
    transform.validate().map_err(|m| format_error(path, m))?;
    if version == counts::VERSION && transform != ExprTransform::RAW_COUNTS {
        return Err(format_error(
            path,
            "integer expression files require raw counts",
        ));
    }

    let field = |offset: usize, what: &str| -> Result<usize, ExprBinError> {
        to_usize(read_u64(header, offset), what).map_err(|m| format_error(path, m))
    };
    let values_offset = field(40, "values_offset")?;
    let values_bytes = field(48, "values_bytes")?;
    let gene_names_offset = field(56, "gene_names_offset")?;
    let gene_names_bytes = field(64, "gene_names_bytes")?;
    let sample_names_offset = field(72, "sample_names_offset")?;
    let sample_names_bytes = field(80, "sample_names_bytes")?;
    let ids_offset = field(112, "feature_ids_offset")?;
    let ids_bytes = field(120, "feature_ids_bytes")?;
    if (flags & HAS_IDS != 0) != (ids_bytes != 0) {
        return Err(format_error(path, "feature ID flag and size disagree"));
    }
    let file_bytes = field(88, "file_bytes")?;

    let values_len = genes
        .checked_mul(samples)
        .ok_or_else(|| format_error(path, "genes * samples overflows usize"))?;
    let layout = canonical_layout(
        path,
        values_len,
        value_width(version),
        (gene_names_bytes != 0).then_some(gene_names_bytes),
        (sample_names_bytes != 0).then_some(sample_names_bytes),
        (ids_bytes != 0).then_some(ids_bytes),
    )?;
    let declared = [
        ("feature_ids", ids_offset, layout.feature_ids_offset),
        ("values", values_offset, HEADER_LEN_V2),
        ("gene_names", gene_names_offset, layout.gene_names_offset),
        (
            "sample_names",
            sample_names_offset,
            layout.sample_names_offset,
        ),
    ];
    for (name, actual, expected) in declared {
        if actual != expected {
            return Err(format_error(
                path,
                format!("{name} offset {actual} violates canonical layout (expected {expected})"),
            ));
        }
    }
    if values_bytes != layout.values_bytes {
        return Err(format_error(
            path,
            "values_bytes does not match genes * samples",
        ));
    }
    if file_bytes != layout.file_bytes || file_bytes != mmap.len() {
        return Err(ExprBinError::SizeMismatch {
            path: path.to_path_buf(),
            expected: layout.file_bytes,
            actual: mmap.len(),
        });
    }

    let expected_data_crc = read_u64(header, 96);
    let strict = policy == ExprOpenMode::Strict;
    let values_range = check_range(&mmap, HEADER_LEN_V2, values_bytes, "values")
        .map_err(|m| format_error(path, m))?;
    crate::crc64::checked_payload(
        &mmap[HEADER_LEN_V2..],
        strict.then_some(expected_data_crc),
        version == VERSION,
        || format_error(path, "data_crc64 mismatch"),
        || {
            if strict && version == VERSION {
                // SAFETY: aligned offset and exact float byte count checked above.
                let values = unsafe { section_slice::<f32>(&mmap, &values_range) };
                validate_values(path, values, transform.kind)?;
            }
            Ok(())
        },
    )?;
    let table = |offset: usize, bytes: usize, count: usize, name: &str| {
        if bytes == 0 {
            return Ok(None);
        }
        let r = check_range(&mmap, offset, bytes, name).map_err(|m| format_error(path, m))?;
        StringTableView::validate(&mmap[r.clone()], Some(count), name)
            .map_err(|m| format_error(path, m))?;
        Ok(Some(r))
    };
    let feature_ids_table = table(ids_offset, ids_bytes, genes, "feature_ids")?;
    if strict && let Some(r) = &feature_ids_table {
        validate_unique(
            path,
            StringTableView::from_validated(&mmap[r.clone()]).iter(),
        )?;
    }
    let gene_names_table = table(gene_names_offset, gene_names_bytes, genes, "gene_names")?;
    let sample_names_table = table(
        sample_names_offset,
        sample_names_bytes,
        samples,
        "sample_names",
    )?;
    if strict && let Some(r) = &sample_names_table {
        let names = StringTableView::from_validated(&mmap[r.clone()]);
        validate_unique(path, names.iter())?;
    }

    Ok(ExprBinMmap {
        mmap,
        version,
        genes,
        samples,
        mode,
        transform,
        values_range,
        gene_names_table,
        feature_ids_table,
        sample_names_table,
        data_crc64: Some(expected_data_crc),
        validation: crate::organelle_bin::ValidationStatus {
            checksum_verified: strict,
            content_verified: strict,
        },
    })
}
