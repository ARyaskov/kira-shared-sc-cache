use super::*;

/// Open with [`SharedCacheOpenOptions::STRICT`].
///
/// # Safety
///
/// The caller must prevent in-place changes (including truncation) by any
/// process from opening the file until all views and borrows are dropped.
/// Atomic replacement is allowed. If this cannot be guaranteed, use
/// [`read_shared_cache_snapshot`]. Validation does not enforce immutability.
///
/// ```compile_fail,E0133
/// use kira_shared_sc_cache::mmap_shared_cache;
/// let _ = mmap_shared_cache(std::path::Path::new("input.bin"));
/// ```
pub unsafe fn mmap_shared_cache(path: &Path) -> Result<SharedCacheMmap, SharedCacheError> {
    // SAFETY: The caller guarantees immutability for the entire mapping.
    unsafe { mmap_shared_cache_with(path, &SharedCacheOpenOptions::STRICT) }
}

/// Map and validate a cache according to `options`.
///
/// Always performed: header CRC, canonical section and block layout,
/// bounds and string-table structure. Subject to `options`: payload
/// checksum, CSC scan, uniqueness, statistics and layer checks.
///
/// # Safety
///
/// The caller must prevent in-place changes (including truncation) by any
/// process from opening the file until all views and borrows are dropped.
/// Atomic replacement is allowed. If this cannot be guaranteed, use
/// [`read_shared_cache_snapshot`]. Validation does not enforce immutability.
pub unsafe fn mmap_shared_cache_with(
    path: &Path,
    options: &SharedCacheOpenOptions,
) -> Result<SharedCacheMmap, SharedCacheError> {
    let io = |source| SharedCacheError::Io {
        path: path.to_path_buf(),
        source,
    };
    let file = File::open(path).map_err(io)?;
    let metadata = file.metadata().map_err(io)?;
    if metadata.len() < HEADER_SIZE as u64 {
        return Err(format_error(path, "file too small"));
    }

    // SAFETY: The caller guarantees no in-place changes until the view is dropped.
    let mmap = unsafe { Mmap::map(&file).map_err(io)? };
    #[cfg(unix)]
    if options.verify_checksum || options.validate_content {
        // Both validation passes traverse data sequentially.
        let _ = mmap.advise(memmap2::Advice::Sequential);
    }

    decode_shared_cache(path, CacheBytes::Mapped(mmap), options)
}

/// Read and strictly validate a KORG cache in aligned private memory.
///
/// This view does not require a file mapping or an immutable source file.
/// Changes after the read do not affect it. A modification during the read
/// can cause an I/O or validation error. Memory use includes a complete
/// copy of the binary cache.
pub fn read_shared_cache_snapshot(path: &Path) -> Result<SharedCacheMmap, SharedCacheError> {
    use std::io::{Read, Seek, SeekFrom};

    let io = |source| SharedCacheError::Io {
        path: path.to_path_buf(),
        source,
    };
    let mut file = File::open(path).map_err(io)?;
    let len = file_len(path, file.metadata().map_err(io)?.len())?;
    if len < HEADER_SIZE {
        return Err(format_error(path, "file too small"));
    }
    // Reject a bad header before allocating storage for the payload.
    let mut header = [0u8; HEADER_SIZE];
    file.read_exact(&mut header).map_err(io)?;
    parse_header(path, &header, len)?;
    file.seek(SeekFrom::Start(0)).map_err(io)?;

    let bytes = CacheBytes::read_snapshot(&mut file, len).map_err(io)?;
    decode_shared_cache(path, bytes, &SharedCacheOpenOptions::STRICT)
}

fn decode_shared_cache(
    path: &Path,
    bytes: CacheBytes,
    options: &SharedCacheOpenOptions,
) -> Result<SharedCacheMmap, SharedCacheError> {
    let mmap: &[u8] = &bytes;
    let header = mmap
        .get(..HEADER_SIZE)
        .ok_or_else(|| format_error(path, "file too small"))?;
    let parsed = parse_header(path, header, mmap.len())?;

    let field = |offset: usize, what: &str| -> Result<usize, SharedCacheError> {
        to_usize(read_u64(header, offset), what).map_err(|m| format_error(path, &m))
    };
    let n_genes = field(16, "n_genes")?;
    let n_cells = field(24, "n_cells")?;
    let nnz = field(32, "nnz")?;

    let genes_table_offset = field(40, "genes_table_offset")?;
    let genes_table_bytes = field(48, "genes_table_bytes")?;
    let barcodes_table_offset = field(56, "barcodes_table_offset")?;
    let barcodes_table_bytes = field(64, "barcodes_table_bytes")?;
    let col_ptr_offset = field(72, "col_ptr_offset")?;
    let row_idx_offset = field(80, "row_idx_offset")?;
    let values_u32_offset = field(88, "values_u32_offset")?;

    let n_blocks = field(96, "n_blocks")?;
    let blocks_offset = field(104, "blocks_offset")?;

    // The block table sits right after values_u32; its entries are needed to
    // finish the layout, so validate it before anything else past the header.
    let base = canonical_layout(
        path,
        n_cells,
        nnz,
        genes_table_bytes,
        barcodes_table_bytes,
        &[],
    )?;
    let mut entries: Vec<BlockEntry> = Vec::new();
    let expected_table_offset = base.blocks_table_offset;
    if blocks_offset != expected_table_offset {
        return Err(format_error(
            path,
            &format!(
                "blocks_offset {blocks_offset} violates canonical layout (expected {expected_table_offset})"
            ),
        ));
    }
    let table_bytes = n_blocks
        .checked_mul(BLOCK_ENTRY_SIZE)
        .ok_or_else(|| format_error(path, "block table size overflows usize"))?;
    let table_range = range(path, mmap, blocks_offset, table_bytes, "block table")?;
    entries
        .try_reserve_exact(n_blocks)
        .map_err(|_| format_error(path, "cannot reserve block table"))?;
    for entry in mmap[table_range].as_chunks::<BLOCK_ENTRY_SIZE>().0 {
        entries.push(BlockEntry::decode(entry).map_err(|m| format_error(path, &m))?);
    }
    let block_sizes = entries
        .iter()
        .map(|e| to_usize(e.bytes, "block size").map_err(|m| format_error(path, &m)))
        .collect::<Result<Vec<usize>, _>>()?;
    let layout = canonical_layout(
        path,
        n_cells,
        nnz,
        genes_table_bytes,
        barcodes_table_bytes,
        &block_sizes,
    )?;

    let declared = [
        ("genes_table", genes_table_offset, layout.genes_table_offset),
        (
            "barcodes_table",
            barcodes_table_offset,
            layout.barcodes_table_offset,
        ),
        ("col_ptr", col_ptr_offset, layout.col_ptr_offset),
        ("row_idx", row_idx_offset, layout.row_idx_offset),
        ("values_u32", values_u32_offset, layout.values_u32_offset),
    ];
    for (name, actual, expected) in declared {
        if actual != expected {
            return Err(format_error(
                path,
                &format!("{name} offset {actual} violates canonical layout (expected {expected})"),
            ));
        }
    }
    for (i, (entry, expected)) in entries.iter().zip(&layout.blocks).enumerate() {
        if entry.offset != expected.start as u64 {
            return Err(format_error(
                path,
                &format!(
                    "block {i} offset {} violates canonical layout (expected {})",
                    entry.offset, expected.start
                ),
            ));
        }
    }
    if layout.file_bytes != mmap.len() {
        return Err(format_error(
            path,
            "file_bytes does not match canonical section layout",
        ));
    }

    if options.validate_content
        && !crate::bytes::zero_padding(
            mmap,
            HEADER_SIZE,
            [
                (genes_table_offset, genes_table_bytes),
                (barcodes_table_offset, barcodes_table_bytes),
                (col_ptr_offset, layout.col_ptr_bytes),
                (row_idx_offset, layout.row_idx_bytes),
                (values_u32_offset, layout.values_u32_bytes),
                (blocks_offset, table_bytes),
            ]
            .into_iter()
            .chain(layout.blocks.iter().map(|r| (r.start, r.len()))),
        )
    {
        return Err(format_error(path, "nonzero section padding"));
    }
    let data_crc64 = parsed.data_crc64;
    let (genes_table, barcodes_table, col_ptr_range, row_idx_range, values_u32_range, blocks) =
        crate::crc64::checked_payload(
            &mmap[HEADER_SIZE..],
            data_crc64.filter(|_| options.verify_checksum),
            options.validate_content,
            || format_error(path, "data_crc64 mismatch"),
            || {
                let genes_table = validate_table(
                    path,
                    mmap,
                    layout.genes_table_offset,
                    genes_table_bytes,
                    Some(n_genes),
                    "genes",
                )?;
                let barcodes_table = validate_table(
                    path,
                    mmap,
                    layout.barcodes_table_offset,
                    barcodes_table_bytes,
                    Some(n_cells),
                    "barcodes",
                )?;
                if options.validate_content {
                    let barcodes = StringTableView::from_validated(&mmap[barcodes_table.clone()]);
                    validate_unique(path, barcodes.iter(), "barcodes")?;
                }

                let col_ptr_range = range(
                    path,
                    mmap,
                    layout.col_ptr_offset,
                    layout.col_ptr_bytes,
                    "col_ptr",
                )?;
                let row_idx_range = range(
                    path,
                    mmap,
                    layout.row_idx_offset,
                    layout.row_idx_bytes,
                    "row_idx",
                )?;
                let values_u32_range = range(
                    path,
                    mmap,
                    layout.values_u32_offset,
                    layout.values_u32_bytes,
                    "values_u32",
                )?;

                // SAFETY: ranges are in bounds, 64-byte aligned (canonical layout) and
                // sized as exact multiples of the element width.
                let col_ptr = unsafe { section_slice::<u64>(mmap, &col_ptr_range) };
                let row_idx = unsafe { section_slice::<u32>(mmap, &row_idx_range) };
                let values_u32 = unsafe { section_slice::<u32>(mmap, &values_u32_range) };
                let stats = if options.validate_content {
                    Some(scan_csc(path, col_ptr, row_idx, values_u32, n_genes, nnz)?)
                } else {
                    None
                };

                let blocks = decode_blocks(
                    path,
                    &bytes,
                    &entries,
                    &layout.blocks,
                    (n_genes, n_cells),
                    nnz,
                    stats.as_ref(),
                )?;

                Ok((
                    genes_table,
                    barcodes_table,
                    col_ptr_range,
                    row_idx_range,
                    values_u32_range,
                    blocks,
                ))
            },
        )?;
    #[cfg(unix)]
    if let CacheBytes::Mapped(mmap) = &bytes {
        let advice = match options.access {
            AccessPattern::Normal => memmap2::Advice::Normal,
            AccessPattern::Sequential => memmap2::Advice::Sequential,
            AccessPattern::Random => memmap2::Advice::Random,
        };
        let _ = mmap.advise(advice);
    }

    Ok(SharedCacheMmap {
        assays: Default::default(),
        validation: ValidationStatus {
            checksum_verified: options.verify_checksum,
            content_verified: options.validate_content,
        },
        mmap: bytes,
        n_genes,
        n_cells,
        nnz,
        genes_table,
        barcodes_table,
        data_crc64,
        unknown_block_kinds: blocks.unknown_block_kinds,
        col_ptr_range,
        row_idx_range,
        values_u32_range,
        feature_ids_table: blocks.feature_ids_table,
        feature_types_table: blocks.feature_types_table,
        provenance: blocks.provenance,
        cell_libsize_range: blocks.cell_libsize_range,
        gene_totals_range: blocks.gene_totals_range,
        gene_n_cells_range: blocks.gene_n_cells_range,
        layers: blocks.layers,
    })
}

/// Decoded optional blocks.
#[derive(Default)]
struct DecodedBlocks {
    feature_ids_table: Option<Range<usize>>,
    feature_types_table: Option<Range<usize>>,
    provenance: Option<Provenance>,
    cell_libsize_range: Option<Range<usize>>,
    gene_totals_range: Option<Range<usize>>,
    gene_n_cells_range: Option<Range<usize>>,
    layers: Vec<(LayerMeta, Range<usize>)>,
    unknown_block_kinds: Vec<u32>,
}

/// Validate the block table and decode every block.
///
/// Entries must be sorted by ascending kind; a kind may appear once, except
/// `Layer`, whose entries are sorted by strictly ascending name.
fn decode_blocks(
    path: &Path,
    mmap: &CacheBytes,
    entries: &[BlockEntry],
    ranges: &[Range<usize>],
    (n_genes, n_cells): (usize, usize),
    nnz: usize,
    stats: Option<&CscStats>,
) -> Result<DecodedBlocks, SharedCacheError> {
    let mut out = DecodedBlocks::default();
    let mut prev: Option<(u32, &str)> = None;
    for (entry, r) in entries.iter().zip(ranges) {
        let kind = BlockKind::from_u32(entry.kind);
        if let Some((prev_kind, prev_name)) = prev {
            // Equal kinds are only legal for multi-instance kinds (Layer,
            // and by extension kinds this reader does not know), ordered by
            // strictly ascending name.
            let multi_instance = matches!(kind, Some(BlockKind::Layer) | None);
            let ordered = match entry.kind.cmp(&prev_kind) {
                std::cmp::Ordering::Greater => true,
                std::cmp::Ordering::Equal => multi_instance && entry.name.as_str() > prev_name,
                std::cmp::Ordering::Less => false,
            };
            if !ordered {
                return Err(format_error(
                    path,
                    "block table must be sorted by ascending kind (and layer name) without duplicates",
                ));
            }
        }
        prev = Some((entry.kind, entry.name.as_str()));

        // An unknown extension: the layout and checksum already
        // covered it, its meaning is unknown, so skip it and report it.
        let Some(kind) = kind else {
            out.unknown_block_kinds.push(entry.kind);
            continue;
        };

        let payload = &mmap[r.clone()];
        let table = |expected: Option<usize>, name: &str| {
            parse_string_table(payload, expected, name).map_err(|m| format_error(path, &m))
        };
        let expect_plain = |name: &str| -> Result<(), SharedCacheError> {
            if entry.flags != 0 || !entry.name.is_empty() {
                return Err(format_error(
                    path,
                    &format!("{name} block must have flags=0 and an empty name"),
                ));
            }
            Ok(())
        };
        match kind {
            BlockKind::FeatureIds => {
                expect_plain("FeatureIds")?;
                let ids = StringTableView::validate(payload, Some(n_genes), "feature_ids")
                    .map_err(|m| format_error(path, &m))?;
                if stats.is_some() {
                    validate_unique(path, ids.iter(), "feature_ids")?;
                }
                out.feature_ids_table = Some(r.clone());
            }
            BlockKind::FeatureTypes => {
                expect_plain("FeatureTypes")?;
                let types = StringTableView::validate(payload, Some(n_genes), "feature_types")
                    .map_err(|m| format_error(path, &m))?;
                if stats.is_some() {
                    validate_assays(path, types.iter())?;
                }
                out.feature_types_table = Some(r.clone());
            }
            BlockKind::Provenance => {
                expect_plain("Provenance")?;
                let pairs = table(None, "provenance")?;
                out.provenance =
                    Some(Provenance::from_pairs(&pairs).map_err(|m| format_error(path, &m))?);
            }
            BlockKind::CellLibsize => {
                expect_plain("CellLibsize")?;
                // SAFETY: block payloads are 64-byte aligned and in bounds.
                let stored = unsafe { stats_slice::<u64>(path, mmap, r, n_cells, "CellLibsize")? };
                if stats.is_some_and(|s| stored != s.cell_libsize.as_slice()) {
                    return Err(format_error(
                        path,
                        "CellLibsize block disagrees with the matrix",
                    ));
                }
                out.cell_libsize_range = Some(r.clone());
            }
            BlockKind::GeneTotals => {
                expect_plain("GeneTotals")?;
                // SAFETY: see CellLibsize.
                let stored = unsafe { stats_slice::<u64>(path, mmap, r, n_genes, "GeneTotals")? };
                if stats.is_some_and(|s| stored != s.gene_totals.as_slice()) {
                    return Err(format_error(
                        path,
                        "GeneTotals block disagrees with the matrix",
                    ));
                }
                out.gene_totals_range = Some(r.clone());
            }
            BlockKind::GeneNCells => {
                expect_plain("GeneNCells")?;
                // SAFETY: see CellLibsize.
                let stored = unsafe { stats_slice::<u32>(path, mmap, r, n_genes, "GeneNCells")? };
                if stats.is_some_and(|s| stored != s.gene_n_cells.as_slice()) {
                    return Err(format_error(
                        path,
                        "GeneNCells block disagrees with the matrix",
                    ));
                }
                out.gene_n_cells_range = Some(r.clone());
            }
            BlockKind::Layer => {
                crate::blocks::validate_layer_name(&entry.name)
                    .map_err(|m| format_error(path, &m))?;
                let dtype = LayerDtype::from_flags(entry.flags).ok_or_else(|| {
                    format_error(path, &format!("unknown layer dtype flags {}", entry.flags))
                })?;
                if r.len() != nnz * dtype.element_size() {
                    return Err(format_error(
                        path,
                        &format!("layer {:?} must hold nnz values", entry.name),
                    ));
                }
                if stats.is_some() {
                    // SAFETY: the canonical layout and exact typed length were checked above.
                    let values = unsafe {
                        match dtype {
                            LayerDtype::U32 => LayerInput::U32(section_slice(mmap, r)),
                            LayerDtype::F32 => LayerInput::F32(section_slice(mmap, r)),
                        }
                    };
                    crate::layers::validate_values(&entry.name, values)
                        .map_err(|e| format_error(path, &e.to_string()))?;
                }
                out.layers.push((
                    LayerMeta {
                        name: entry.name.clone(),
                        dtype,
                    },
                    r.clone(),
                ));
            }
        }
    }
    if out.cell_libsize_range.is_none()
        || out.gene_totals_range.is_none()
        || out.gene_n_cells_range.is_none()
    {
        return Err(format_error(
            path,
            "KORG v1 requires CellLibsize, GeneTotals and GeneNCells",
        ));
    }
    Ok(out)
}
