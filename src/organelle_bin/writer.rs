use super::*;
use crate::timing::{Phase, WriteTimings};

/// A block ready to be written: table entry fields plus its payload.
struct PendingBlock<'a> {
    kind: BlockKind,
    flags: u32,
    name: &'a str,
    payload: Cow<'a, [u8]>,
}

/// Assemble the statistics and optional blocks in canonical (ascending kind) order.
fn build_blocks<'a>(
    path: &Path,
    input: &SharedCacheWriteInput<'a>,
    stats: &'a CscStats,
) -> Result<Vec<PendingBlock<'a>>, SharedCacheError> {
    let n_genes = input.genes.len();
    let mut blocks = Vec::new();

    if let Some(ids) = input.feature_ids {
        if ids.len() != n_genes {
            return Err(format_error(path, "feature_ids length must equal n_genes"));
        }
        validate_unique(path, ids.iter().map(String::as_str), "feature_ids")?;
        blocks.push(PendingBlock {
            kind: BlockKind::FeatureIds,
            flags: 0,
            name: "",
            payload: Cow::Owned(encode_string_table(ids).map_err(|m| format_error(path, &m))?),
        });
    }
    if let Some(types) = input.feature_types {
        if types.len() != n_genes {
            return Err(format_error(
                path,
                "feature_types length must equal n_genes",
            ));
        }
        validate_assays(path, types.iter().map(String::as_str))?;
        blocks.push(PendingBlock {
            kind: BlockKind::FeatureTypes,
            flags: 0,
            name: "",
            payload: Cow::Owned(encode_string_table(types).map_err(|m| format_error(path, &m))?),
        });
    }
    if let Some(prov) = input.provenance {
        let pairs = prov.to_pairs().map_err(|m| format_error(path, &m))?;
        blocks.push(PendingBlock {
            kind: BlockKind::Provenance,
            flags: 0,
            name: "",
            payload: Cow::Owned(encode_string_table(&pairs).map_err(|m| format_error(path, &m))?),
        });
    }

    blocks.push(PendingBlock {
        kind: BlockKind::CellLibsize,
        flags: 0,
        name: "",
        payload: Cow::Borrowed(le_bytes(&stats.cell_libsize)),
    });
    blocks.push(PendingBlock {
        kind: BlockKind::GeneTotals,
        flags: 0,
        name: "",
        payload: Cow::Borrowed(le_bytes(&stats.gene_totals)),
    });
    blocks.push(PendingBlock {
        kind: BlockKind::GeneNCells,
        flags: 0,
        name: "",
        payload: Cow::Borrowed(le_bytes(&stats.gene_n_cells)),
    });

    let nnz = input.values_u32.len();
    let mut layers: Vec<&Layer<'a>> = input.layers.iter().collect();
    layers.sort_by(|a, b| a.name.cmp(b.name));
    for pair in layers.windows(2) {
        if pair[0].name == pair[1].name {
            return Err(format_error(
                path,
                &format!("duplicate layer name {:?}", pair[0].name),
            ));
        }
    }
    for layer in layers {
        crate::blocks::validate_layer_name(layer.name).map_err(|m| format_error(path, &m))?;
        crate::layers::validate_values(layer.name, layer.values)
            .map_err(|e| format_error(path, &e.to_string()))?;
        let (flags, payload): (u32, &'a [u8]) = match layer.values {
            LayerInput::U32(v) => (LayerDtype::U32 as u32, le_bytes(v)),
            LayerInput::F32(v) => (LayerDtype::F32 as u32, le_bytes(v)),
        };
        if payload.len() != nnz * 4 {
            return Err(format_error(
                path,
                &format!("layer {:?} must hold nnz values", layer.name),
            ));
        }
        blocks.push(PendingBlock {
            kind: BlockKind::Layer,
            flags,
            name: layer.name,
            payload: Cow::Borrowed(payload),
        });
    }

    Ok(blocks)
}

/// Validate `input` and write it atomically to `path` in the newest format
/// version (temporary sibling file, fsync, rename).
///
/// The summary-statistics blocks are always written; feature identity,
/// provenance and layers only when supplied.
pub fn write_shared_cache(
    path: &Path,
    input: &SharedCacheWriteInput<'_>,
) -> Result<(), SharedCacheError> {
    write_shared_cache_with_profile(path, input, crate::layers::VelocityPolicy::ValidateTypes)
}

/// Require an optional velocity partition in addition to the standard
/// type and range checks before replacing the destination.
pub fn write_shared_cache_with_profile(
    path: &Path,
    input: &SharedCacheWriteInput<'_>,
    policy: crate::layers::VelocityPolicy,
) -> Result<(), SharedCacheError> {
    write_observed(path, input, policy, &mut |_| {})
}

/// Write the same KORG bytes with the same validation and durability as
/// [`write_shared_cache_with_profile`], returning per-phase wall times.
/// The ordinary writers do not collect timings.
pub fn write_shared_cache_timed(
    path: &Path,
    input: &SharedCacheWriteInput<'_>,
    policy: crate::layers::VelocityPolicy,
) -> Result<WriteTimings, SharedCacheError> {
    crate::timing::measure(|mut finish| write_observed(path, input, policy, &mut finish))
}

fn write_observed(
    path: &Path,
    input: &SharedCacheWriteInput<'_>,
    policy: crate::layers::VelocityPolicy,
    finish: &mut impl FnMut(Phase),
) -> Result<(), SharedCacheError> {
    let n_genes = input.genes.len();
    let n_cells = input.barcodes.len();
    if input.col_ptr.len() != n_cells + 1 {
        return Err(format_error(path, "col_ptr length must be n_cells + 1"));
    }
    if input.row_idx.len() != input.values_u32.len() {
        return Err(format_error(path, "row_idx and values_u32 length mismatch"));
    }

    let nnz = input.values_u32.len();
    let stats = scan_csc(
        path,
        input.col_ptr,
        input.row_idx,
        input.values_u32,
        n_genes,
        nnz,
    )?;

    finish(Phase::Csc);
    validate_unique(path, input.barcodes.iter().map(String::as_str), "barcodes")?;
    let genes_table = encode_string_table(input.genes).map_err(|m| format_error(path, &m))?;
    let barcodes_table = encode_string_table(input.barcodes).map_err(|m| format_error(path, &m))?;

    let blocks = build_blocks(path, input, &stats)?;
    if policy == crate::layers::VelocityPolicy::RequireRawCountPartition {
        let mut partition = [&[][..]; 3];
        for (i, name) in crate::layers::VELOCITY_LAYERS.iter().enumerate() {
            let Some(LayerInput::U32(v)) = input
                .layers
                .iter()
                .find(|layer| layer.name == *name)
                .map(|l| l.values)
            else {
                return Err(format_error(
                    path,
                    &format!("missing velocity layer {name}"),
                ));
            };
            partition[i] = v;
        }
        crate::layers::validate_partition(input.values_u32, partition)
            .map_err(|e| format_error(path, &e.to_string()))?;
    }

    let block_sizes: Vec<usize> = blocks.iter().map(|b| b.payload.len()).collect();
    let layout = canonical_layout(
        path,
        n_cells,
        nnz,
        genes_table.len(),
        barcodes_table.len(),
        &block_sizes,
    )?;

    finish(Phase::Metadata);
    crate::atomic::replace_observed(
        path,
        |tmp, finish| {
            write_cache_file(
                tmp,
                path,
                input,
                (&genes_table, &barcodes_table),
                &blocks,
                &layout,
                finish,
            )
        },
        |source| SharedCacheError::Io {
            path: path.to_path_buf(),
            source,
        },
        finish,
    )
}

/// Serialize the cache into the reserved file; `path` is only used for error context.
///
/// Sections are written in canonical order while a running CRC covers every
/// payload byte, including the zero padding between sections, so the header
/// (written last) carries the checksum of exactly `header_size..file_bytes`.
fn write_cache_file(
    file: File,
    path: &Path,
    input: &SharedCacheWriteInput<'_>,
    (genes_table, barcodes_table): (&[u8], &[u8]),
    blocks: &[PendingBlock<'_>],
    layout: &SectionLayout,
    finish: &mut impl FnMut(Phase),
) -> Result<(), SharedCacheError> {
    let io = |source| SharedCacheError::Io {
        path: path.to_path_buf(),
        source,
    };

    file.set_len(layout.file_bytes as u64).map_err(io)?;
    let mut writer = BufWriter::with_capacity(WRITE_BUF, file);
    finish(Phase::FileIo);
    let mut hasher = Crc64Ecma::new();

    let mut block_table = Vec::with_capacity(blocks.len() * BLOCK_ENTRY_SIZE);
    for (b, r) in blocks.iter().zip(&layout.blocks) {
        let entry = BlockEntry {
            kind: b.kind as u32,
            flags: b.flags,
            offset: r.start as u64,
            bytes: b.payload.len() as u64,
            name: b.name.to_string(),
        };
        block_table.extend_from_slice(&entry.encode());
    }

    let mut cursor = HEADER_SIZE;
    let mut sections: Vec<(usize, &[u8])> = vec![
        (layout.genes_table_offset, genes_table),
        (layout.barcodes_table_offset, barcodes_table),
        (layout.col_ptr_offset, le_bytes(input.col_ptr)),
        (layout.row_idx_offset, le_bytes(input.row_idx)),
        (layout.values_u32_offset, le_bytes(input.values_u32)),
    ];
    sections.push((layout.blocks_table_offset, &block_table));
    for (b, r) in blocks.iter().zip(&layout.blocks) {
        sections.push((r.start, &b.payload));
    }
    finish(Phase::Encoding);
    for (offset, bytes) in sections {
        debug_assert!(offset >= cursor && offset - cursor < ALIGNMENT);
        hasher.update(&ZERO_PAD[..offset - cursor]);
        hasher.update(bytes);
        finish(Phase::Crc);
        write_at(&mut writer, offset, bytes).map_err(io)?;
        cursor = offset + bytes.len();
        finish(Phase::FileIo);
    }
    debug_assert_eq!(cursor, layout.file_bytes);
    let data_crc64 = hasher.finalize();

    let mut header = [0u8; HEADER_SIZE];
    header[0..4].copy_from_slice(MAGIC);
    write_u16(&mut header, 4, VERSION_MAJOR);
    write_u16(&mut header, 6, VERSION_MINOR);
    write_u32(&mut header, 8, ENDIAN_TAG);
    write_u32(&mut header, 12, HEADER_SIZE as u32);
    write_u64(&mut header, 16, input.genes.len() as u64);
    write_u64(&mut header, 24, input.barcodes.len() as u64);
    write_u64(&mut header, 32, input.values_u32.len() as u64);
    write_u64(&mut header, 40, layout.genes_table_offset as u64);
    write_u64(&mut header, 48, genes_table.len() as u64);
    write_u64(&mut header, 56, layout.barcodes_table_offset as u64);
    write_u64(&mut header, 64, barcodes_table.len() as u64);
    write_u64(&mut header, 72, layout.col_ptr_offset as u64);
    write_u64(&mut header, 80, layout.row_idx_offset as u64);
    write_u64(&mut header, 88, layout.values_u32_offset as u64);
    write_u64(&mut header, 96, blocks.len() as u64);
    write_u64(&mut header, 104, layout.blocks_table_offset as u64);
    write_u64(&mut header, 112, layout.file_bytes as u64);
    write_u64(&mut header, 128, data_crc64);
    finish(Phase::Encoding);
    let header_crc64 = crc64_ecma(&header);
    finish(Phase::Crc);
    write_u64(&mut header, 120, header_crc64);
    write_at(&mut writer, 0, &header).map_err(io)?;

    let file = writer.into_inner().map_err(|err| io(err.into_error()))?;
    finish(Phase::FileIo);
    file.sync_all().map_err(io)?;
    finish(Phase::FileSync);
    Ok(())
}
