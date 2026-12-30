use super::*;

/// Write a matrix with unknown mode and transform; see
/// [`write_expr_bin_with_metadata`].
pub fn write_expr_bin(
    path: &Path,
    genes: usize,
    samples: usize,
    values: &[f32],
) -> Result<(), ExprBinError> {
    write_expr_bin_with_mode(path, genes, samples, values, ExprCacheMode::Unknown)
}

/// Write a matrix with the given mode and an unknown transform; see
/// [`write_expr_bin_with_metadata`].
pub fn write_expr_bin_with_mode(
    path: &Path,
    genes: usize,
    samples: usize,
    values: &[f32],
    mode: ExprCacheMode,
) -> Result<(), ExprBinError> {
    write_expr_bin_with_metadata(
        path,
        &ExprBinWriteInput {
            genes,
            samples,
            values,
            mode,
            ..Default::default()
        },
    )
}

/// Validate `input` and write it atomically to `path` as format version 2.
pub fn write_expr_bin_with_metadata(
    path: &Path,
    input: &ExprBinWriteInput<'_>,
) -> Result<(), ExprBinError> {
    write_expr_bin_with_ids(path, input, None)
}
/// Write expression values with an optional independent stable row axis.
pub fn write_expr_bin_with_ids(
    path: &Path,
    input: &ExprBinWriteInput<'_>,
    feature_ids: Option<&[String]>,
) -> Result<(), ExprBinError> {
    validate_values(path, input.values, input.transform.kind)?;
    write_dense(
        path,
        DenseInput {
            feature_ids,
            genes: input.genes,
            samples: input.samples,
            values: DenseValues::Float(input.values),
            mode: input.mode,
            transform: input.transform,
            gene_names: input.gene_names,
            sample_names: input.sample_names,
        },
    )
}

#[derive(Clone, Copy)]
pub(super) enum DenseValues<'a> {
    Float(&'a [f32]),
    Counts(&'a [u64]),
}

impl<'a> DenseValues<'a> {
    fn len(self) -> usize {
        match self {
            Self::Float(values) => values.len(),
            Self::Counts(values) => values.len(),
        }
    }

    fn version(self) -> u32 {
        match self {
            Self::Float(_) => VERSION,
            Self::Counts(_) => counts::VERSION,
        }
    }

    fn bytes(self) -> &'a [u8] {
        match self {
            Self::Float(values) => le_bytes(values),
            Self::Counts(values) => le_bytes(values),
        }
    }
}

pub(super) struct DenseInput<'a> {
    pub(super) feature_ids: Option<&'a [String]>,
    pub(super) genes: usize,
    pub(super) samples: usize,
    pub(super) values: DenseValues<'a>,
    pub(super) mode: ExprCacheMode,
    pub(super) transform: ExprTransform,
    pub(super) gene_names: Option<&'a [String]>,
    pub(super) sample_names: Option<&'a [String]>,
}

pub(super) fn value_width(version: u32) -> usize {
    if version == counts::VERSION { 8 } else { 4 }
}

pub(super) fn write_dense(path: &Path, input: DenseInput<'_>) -> Result<(), ExprBinError> {
    let expected_values_len =
        input
            .genes
            .checked_mul(input.samples)
            .ok_or_else(|| ExprBinError::SizeMismatch {
                path: path.to_path_buf(),
                expected: usize::MAX,
                actual: input.values.len(),
            })?;
    if input.values.len() != expected_values_len {
        return Err(ExprBinError::SizeMismatch {
            path: path.to_path_buf(),
            expected: expected_values_len,
            actual: input.values.len(),
        });
    }
    let genes = u32::try_from(input.genes)
        .map_err(|_| format_error(path, "genes exceeds the u32 range of the header"))?;
    let samples = u32::try_from(input.samples)
        .map_err(|_| format_error(path, "samples exceeds the u32 range of the header"))?;
    input
        .transform
        .validate()
        .map_err(|m| format_error(path, m))?;

    let ids = input
        .feature_ids
        .map(|names| {
            if names.len() != input.genes {
                return Err(format_error(path, "feature ID count does not match genes"));
            }
            validate_unique(path, names.iter().map(String::as_str))?;
            encode_string_table(names).map_err(|e| format_error(path, e))
        })
        .transpose()?;
    let gene_names = match input.gene_names {
        Some(names) => {
            if names.len() != input.genes {
                return Err(format_error(path, "gene_names length must equal genes"));
            }
            Some(encode_string_table(names).map_err(|m| format_error(path, m))?)
        }
        None => None,
    };
    let sample_names = match input.sample_names {
        Some(names) => {
            if names.len() != input.samples {
                return Err(format_error(path, "sample_names length must equal samples"));
            }
            validate_unique(path, names.iter().map(String::as_str))?;
            Some(encode_string_table(names).map_err(|m| format_error(path, m))?)
        }
        None => None,
    };
    let layout = canonical_layout(
        path,
        input.values.len(),
        value_width(input.values.version()),
        gene_names.as_ref().map(Vec::len),
        sample_names.as_ref().map(Vec::len),
        ids.as_ref().map(Vec::len),
    )?;

    replace_atomically(
        path,
        |tmp| {
            write_file(
                tmp,
                path,
                &input,
                genes,
                samples,
                gene_names.as_deref(),
                sample_names.as_deref(),
                ids.as_deref(),
                &layout,
            )
        },
        |source| ExprBinError::Io {
            path: path.to_path_buf(),
            source,
        },
    )
}

#[allow(clippy::too_many_arguments)]
fn write_file(
    file: File,
    path: &Path,
    input: &DenseInput<'_>,
    genes: u32,
    samples: u32,
    gene_names: Option<&[u8]>,
    sample_names: Option<&[u8]>,
    ids: Option<&[u8]>,
    layout: &Layout,
) -> Result<(), ExprBinError> {
    let io = |source| ExprBinError::Io {
        path: path.to_path_buf(),
        source,
    };
    file.set_len(layout.file_bytes as u64).map_err(io)?;
    let mut writer = BufWriter::with_capacity(WRITE_BUF, file);
    let mut hasher = Crc64Ecma::new();

    let mut sections: Vec<(usize, &[u8])> = vec![(HEADER_LEN_V2, input.values.bytes())];
    if let Some(table) = gene_names {
        sections.push((layout.gene_names_offset, table));
    }
    if let Some(table) = sample_names {
        sections.push((layout.sample_names_offset, table));
    }
    if let Some(table) = ids {
        sections.push((layout.feature_ids_offset, table));
    }
    let mut cursor = HEADER_LEN_V2;
    for (offset, bytes) in sections {
        debug_assert!(offset >= cursor && offset - cursor < ALIGNMENT);
        hasher.update(&ZERO_PAD[..offset - cursor]);
        hasher.update(bytes);
        write_at(&mut writer, offset, bytes).map_err(io)?;
        cursor = offset + bytes.len();
    }
    debug_assert_eq!(cursor, layout.file_bytes);
    let data_crc64 = hasher.finalize();

    let mut header = [0u8; HEADER_LEN_V2];
    header[..8].copy_from_slice(MAGIC);
    write_u32(&mut header, 8, input.values.version());
    write_u32(&mut header, 12, genes);
    write_u32(&mut header, 16, samples);
    write_u32(
        &mut header,
        20,
        input.mode.to_flags() | if ids.is_some() { HAS_IDS } else { 0 },
    );
    if let Some(table) = ids {
        write_u64(&mut header, 112, layout.feature_ids_offset as u64);
        write_u64(&mut header, 120, table.len() as u64);
    }
    write_u32(&mut header, 24, input.transform.kind as u32);
    write_u32(&mut header, 28, input.transform.log_base as u32);
    write_f32(&mut header, 32, input.transform.scale_factor);
    write_f32(&mut header, 36, input.transform.pseudocount);
    write_u64(&mut header, 40, HEADER_LEN_V2 as u64);
    write_u64(&mut header, 48, layout.values_bytes as u64);
    write_u64(&mut header, 56, layout.gene_names_offset as u64);
    write_u64(&mut header, 64, gene_names.map_or(0, |t| t.len()) as u64);
    write_u64(&mut header, 72, layout.sample_names_offset as u64);
    write_u64(&mut header, 80, sample_names.map_or(0, |t| t.len()) as u64);
    write_u64(&mut header, 88, layout.file_bytes as u64);
    write_u64(&mut header, 96, data_crc64);
    let header_crc64 = crc64_ecma(&header);
    write_u64(&mut header, 104, header_crc64);
    write_at(&mut writer, 0, &header).map_err(io)?;

    let file = writer.into_inner().map_err(|err| io(err.into_error()))?;
    file.sync_all().map_err(io)
}
