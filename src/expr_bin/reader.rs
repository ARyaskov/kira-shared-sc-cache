use super::*;

/// Map and fully validate a floating-point `expr.bin` file.
///
/// # Safety
///
/// The caller must prevent in-place changes (including truncation) by any
/// process from opening the file until all views and borrows are dropped.
/// Atomic replacement is allowed. If this cannot be guaranteed, use
/// [`read_expr_bin_snapshot`]. Validation does not enforce immutability.
///
/// ```compile_fail,E0133
/// use kira_shared_sc_cache::expr_bin::mmap_expr_bin;
/// let _ = mmap_expr_bin(std::path::Path::new("input.bin"));
/// ```
pub unsafe fn mmap_expr_bin(path: &Path) -> Result<ExprBinMmap, ExprBinError> {
    // SAFETY: The caller guarantees immutability for the entire mapping.
    unsafe { mmap_expr_bin_with(path, ExprOpenMode::Strict) }
}
/// Validation policy for expression files.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum ExprOpenMode {
    /// Verify all values, identities and the payload checksum.
    #[default]
    Strict,
    /// Check structure and header only. Use only with immutable, previously verified input.
    Trusted,
}
/// Map with an explicit validation policy.
///
/// # Safety
///
/// The caller must prevent in-place changes (including truncation) by any
/// process from opening the file until all views and borrows are dropped.
/// Atomic replacement is allowed. If this cannot be guaranteed, use
/// [`read_expr_bin_snapshot`]. Validation does not enforce immutability.
pub unsafe fn mmap_expr_bin_with(
    path: &Path,
    policy: ExprOpenMode,
) -> Result<ExprBinMmap, ExprBinError> {
    // SAFETY: The caller guarantees immutability for the entire mapping.
    unsafe { open_dense(path, Some(ValueType::F32), policy) }.map(|(_, mapping)| mapping)
}

/// # Safety
/// The caller guarantees the file is immutable throughout the mapping.
pub(super) unsafe fn open_dense(
    path: &Path,
    expected_type: Option<ValueType>,
    policy: ExprOpenMode,
) -> Result<(ValueType, ExprBinMmap), ExprBinError> {
    let io = |source| ExprBinError::Io {
        path: path.to_path_buf(),
        source,
    };
    let file = File::open(path).map_err(io)?;
    let metadata = file.metadata().map_err(io)?;
    // Read the magic and version before requiring the complete header.
    if metadata.len() < 12 {
        return Err(ExprBinError::Truncated {
            path: path.to_path_buf(),
        });
    }

    // SAFETY: The caller guarantees no in-place changes until the view is dropped.
    let mmap = unsafe { Mmap::map(&file).map_err(io)? };
    #[cfg(unix)]
    {
        let _ = mmap.advise(memmap2::Advice::Sequential);
    }

    decode_dense(path, CacheBytes::Mapped(mmap), expected_type, policy)
}

/// Read and strictly validate floating-point expression in a private snapshot.
///
/// The view owns a copy of the file and survives later changes to the source.
/// A concurrent modification during the read can produce an I/O or
/// validation error.
pub fn read_expr_bin_snapshot(path: &Path) -> Result<ExprBinMmap, ExprBinError> {
    read_dense_snapshot(path, Some(ValueType::F32)).map(|(_, view)| view)
}

pub(super) fn read_dense_snapshot(
    path: &Path,
    expected_type: Option<ValueType>,
) -> Result<(ValueType, ExprBinMmap), ExprBinError> {
    use std::io::{Read, Seek, SeekFrom};

    let io = |source| ExprBinError::Io {
        path: path.to_path_buf(),
        source,
    };
    let mut file = File::open(path).map_err(io)?;
    let len = to_usize(file.metadata().map_err(io)?.len(), "file length")
        .map_err(|m| format_error(path, m))?;
    let mut prefix = [0u8; HEADER_LEN];
    let prefix_len = len.min(HEADER_LEN);
    file.read_exact(&mut prefix[..prefix_len]).map_err(io)?;
    let header = checked_header(path, &prefix[..prefix_len])?;
    let declared_len =
        to_usize(read_u64(header, 88), "file_bytes").map_err(|m| format_error(path, m))?;
    if declared_len != len {
        return Err(ExprBinError::SizeMismatch {
            path: path.to_path_buf(),
            expected: declared_len,
            actual: len,
        });
    }
    file.seek(SeekFrom::Start(0)).map_err(io)?;

    let bytes = CacheBytes::read_snapshot(&mut file, len).map_err(io)?;
    decode_dense(path, bytes, expected_type, ExprOpenMode::Strict)
}

fn decode_dense(
    path: &Path,
    bytes: CacheBytes,
    expected_type: Option<ValueType>,
    policy: ExprOpenMode,
) -> Result<(ValueType, ExprBinMmap), ExprBinError> {
    let mmap: &[u8] = &bytes;
    let header = checked_header(path, mmap)?;
    let genes = read_u32(header, 12) as usize;
    let samples = read_u32(header, 16) as usize;
    let flags = read_u32(header, 20);
    if flags & !(MODE_MASK | HAS_IDS | U64_COUNTS) != 0 {
        return Err(format_error(path, "unknown flag bits set"));
    }
    let value_type = match flags & U64_COUNTS {
        0 => ValueType::F32,
        _ => ValueType::U64,
    };
    if let Some(expected) = expected_type
        && value_type != expected
    {
        return Err(format_error(
            path,
            match expected {
                ValueType::F32 => "expected f32 expression values, found u64 counts",
                ValueType::U64 => "expected u64 counts, found f32 expression values",
            },
        ));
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
    if value_type == ValueType::U64 && transform != ExprTransform::RAW_COUNTS {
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
        value_type.width(),
        (gene_names_bytes != 0).then_some(gene_names_bytes),
        (sample_names_bytes != 0).then_some(sample_names_bytes),
        (ids_bytes != 0).then_some(ids_bytes),
    )?;
    let declared = [
        ("feature_ids", ids_offset, layout.feature_ids_offset),
        ("values", values_offset, HEADER_LEN),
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
    if policy == ExprOpenMode::Strict
        && !crate::bytes::zero_padding(
            mmap,
            HEADER_LEN,
            [
                (HEADER_LEN, values_bytes),
                (gene_names_offset, gene_names_bytes),
                (sample_names_offset, sample_names_bytes),
                (ids_offset, ids_bytes),
            ]
            .into_iter()
            .filter(|&(offset, _)| offset != 0),
        )
    {
        return Err(format_error(path, "nonzero section padding"));
    }
    let strict = policy == ExprOpenMode::Strict;
    let values_range =
        check_range(mmap, HEADER_LEN, values_bytes, "values").map_err(|m| format_error(path, m))?;
    crate::crc64::checked_payload(
        &mmap[HEADER_LEN..],
        strict.then_some(expected_data_crc),
        value_type == ValueType::F32,
        || format_error(path, "data_crc64 mismatch"),
        || {
            if strict && value_type == ValueType::F32 {
                // SAFETY: aligned offset and exact float byte count checked above.
                let values = unsafe { section_slice::<f32>(mmap, &values_range) };
                validate_values(path, values, transform)?;
            }
            Ok(())
        },
    )?;
    let table = |offset: usize, bytes: usize, count: usize, name: &str| {
        if bytes == 0 {
            return Ok(None);
        }
        let r = check_range(mmap, offset, bytes, name).map_err(|m| format_error(path, m))?;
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

    Ok((
        value_type,
        ExprBinMmap {
            mmap: bytes,
            genes,
            samples,
            mode,
            transform,
            values_range,
            gene_names_table,
            feature_ids_table,
            sample_names_table,
            data_crc64: expected_data_crc,
            validation: crate::organelle_bin::ValidationStatus {
                checksum_verified: strict,
                content_verified: strict,
            },
        },
    ))
}

fn checked_header<'a>(path: &Path, bytes: &'a [u8]) -> Result<&'a [u8], ExprBinError> {
    if bytes.len() < 12 {
        return Err(ExprBinError::Truncated {
            path: path.to_path_buf(),
        });
    }
    if &bytes[..8] == b"KIRAEXP1" {
        return Err(format_error(
            path,
            "KIRAEXP1 is a sparse kira-spliceqc scratch file, expected a dense KIRAMTX cache",
        ));
    }
    if &bytes[..8] != MAGIC {
        return Err(ExprBinError::InvalidMagic {
            path: path.to_path_buf(),
        });
    }
    let version = read_u32(bytes, 8);
    if version != VERSION {
        return Err(ExprBinError::UnsupportedVersion {
            path: path.to_path_buf(),
            version,
        });
    }
    if bytes.len() < HEADER_LEN {
        return Err(ExprBinError::Truncated {
            path: path.to_path_buf(),
        });
    }
    let header = &bytes[..HEADER_LEN];

    let expected_header_crc = read_u64(header, 104);
    let mut signed = [0u8; HEADER_LEN];
    signed.copy_from_slice(header);
    signed[104..112].fill(0);
    if crc64_ecma(&signed) != expected_header_crc {
        return Err(format_error(path, "header_crc64 mismatch"));
    }
    if read_u32(header, 20) & HAS_IDS == 0 && header[112..].iter().any(|&b| b != 0) {
        return Err(format_error(path, "reserved header bytes must be zero"));
    }

    Ok(header)
}
