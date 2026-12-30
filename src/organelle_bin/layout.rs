use super::*;

pub(super) fn parse_header(
    path: &Path,
    header: &[u8],
    file_len: usize,
) -> Result<SharedCacheHeader, SharedCacheError> {
    if &header[0..4] != MAGIC {
        return Err(format_error(path, "invalid magic"));
    }

    if read_u16(header, 4) != VERSION_MAJOR {
        return Err(format_error(path, "unsupported major version"));
    }
    if read_u16(header, 6) != VERSION_MINOR {
        return Err(format_error(path, "unsupported minor version"));
    }
    if read_u32(header, 8) != ENDIAN_TAG {
        return Err(format_error(path, "invalid endian tag"));
    }
    if read_u32(header, 12) as usize != HEADER_SIZE {
        return Err(format_error(path, "unsupported header size"));
    }

    let file_bytes =
        to_usize(read_u64(header, 112), "file_bytes").map_err(|m| format_error(path, &m))?;
    if file_bytes != file_len {
        return Err(format_error(path, "file_bytes mismatch"));
    }

    let n_blocks = read_u64(header, 96);
    let blocks_offset = read_u64(header, 104);
    if n_blocks < 3 || blocks_offset == 0 {
        return Err(format_error(
            path,
            "KORG v1 requires a block table with all three statistics",
        ));
    }

    // Verify header_crc64 with that field zeroed.
    let expected_crc = read_u64(header, 120);
    let mut crc_header = [0u8; HEADER_SIZE];
    crc_header.copy_from_slice(header);
    crc_header[120..128].fill(0);
    if crc64_ecma(&crc_header) != expected_crc {
        return Err(format_error(path, "header_crc64 mismatch"));
    }

    if header[136..].iter().any(|&v| v != 0) {
        return Err(format_error(path, "nonzero reserved header bytes"));
    }

    // Section placement is verified against the canonical layout by the caller.
    Ok(SharedCacheHeader {
        version_major: VERSION_MAJOR,
        version_minor: VERSION_MINOR,
        n_genes: read_u64(header, 16),
        n_cells: read_u64(header, 24),
        nnz: read_u64(header, 32),
        n_blocks,
        file_bytes: file_bytes as u64,
        data_crc64: Some(read_u64(header, 128)),
    })
}

/// Absolute byte offsets of every section, derived from section sizes alone.
///
/// The layout is normative (see CACHE_FILE.md §3): writer and reader share
/// this function, so overlapping, reordered or padded-out sections are
/// rejected on read. A zero-length trailing section may start at `file_bytes`.
pub(super) struct SectionLayout {
    pub(super) genes_table_offset: usize,
    pub(super) barcodes_table_offset: usize,
    pub(super) col_ptr_offset: usize,
    pub(super) col_ptr_bytes: usize,
    pub(super) row_idx_offset: usize,
    pub(super) row_idx_bytes: usize,
    pub(super) values_u32_offset: usize,
    pub(super) values_u32_bytes: usize,
    /// Offset of the mandatory block table.
    pub(super) blocks_table_offset: usize,
    /// Payload range of every block, in table order.
    pub(super) blocks: Vec<Range<usize>>,
    pub(super) file_bytes: usize,
}

pub(super) fn canonical_layout(
    path: &Path,
    n_cells: usize,
    nnz: usize,
    genes_table_bytes: usize,
    barcodes_table_bytes: usize,
    block_sizes: &[usize],
) -> Result<SectionLayout, SharedCacheError> {
    let overflow = || format_error(path, "section layout overflows usize");
    let next = |offset: usize, len: usize| aligned_end(offset, len).ok_or_else(overflow);

    let col_ptr_bytes = n_cells
        .checked_add(1)
        .and_then(|n| n.checked_mul(8))
        .ok_or_else(overflow)?;
    let row_idx_bytes = nnz.checked_mul(4).ok_or_else(overflow)?;
    let values_u32_bytes = row_idx_bytes;

    let genes_table_offset = next(0, HEADER_SIZE)?;
    let barcodes_table_offset = next(genes_table_offset, genes_table_bytes)?;
    let col_ptr_offset = next(barcodes_table_offset, barcodes_table_bytes)?;
    let row_idx_offset = next(col_ptr_offset, col_ptr_bytes)?;
    let values_u32_offset = next(row_idx_offset, row_idx_bytes)?;
    let blocks_table_offset = next(values_u32_offset, values_u32_bytes)?;
    let mut blocks = Vec::with_capacity(block_sizes.len());
    let table_bytes = block_sizes
        .len()
        .checked_mul(BLOCK_ENTRY_SIZE)
        .ok_or_else(overflow)?;
    let mut cursor = (blocks_table_offset, table_bytes);
    for &size in block_sizes {
        let start = next(cursor.0, cursor.1)?;
        let end = start.checked_add(size).ok_or_else(overflow)?;
        blocks.push(start..end);
        cursor = (start, size);
    }
    let file_bytes = cursor.0.checked_add(cursor.1).ok_or_else(overflow)?;

    Ok(SectionLayout {
        genes_table_offset,
        barcodes_table_offset,
        col_ptr_offset,
        col_ptr_bytes,
        row_idx_offset,
        row_idx_bytes,
        values_u32_offset,
        values_u32_bytes,
        blocks_table_offset,
        blocks,
        file_bytes,
    })
}
