use super::*;

/// Per-cell and per-gene sums derived from one pass over the CSC arrays.
pub(super) struct CscStats {
    pub(super) cell_libsize: Vec<u64>,
    pub(super) gene_totals: Vec<u64>,
    pub(super) gene_n_cells: Vec<u32>,
}

/// Validate the canonical CSC invariants and accumulate the summary
/// statistics in the same pass.
///
/// Canonical CSC stores only structural non-zeros: an explicit zero would
/// inflate per-cell "detected genes" derived from `col_ptr` deltas.
pub(super) fn scan_csc<const STATS: bool>(
    path: &Path,
    col_ptr: &[u64],
    row_idx: &[u32],
    values_u32: &[u32],
    n_genes: usize,
    nnz: usize,
) -> Result<CscStats, SharedCacheError> {
    if col_ptr.is_empty() {
        return Err(format_error(path, "col_ptr must not be empty"));
    }
    if col_ptr[0] != 0 {
        return Err(format_error(path, "col_ptr[0] must be 0"));
    }
    if *col_ptr.last().unwrap_or(&0) != nnz as u64 {
        return Err(format_error(path, "col_ptr[n_cells] must equal nnz"));
    }
    if row_idx.len() != nnz || values_u32.len() != nnz {
        return Err(format_error(
            path,
            "row_idx and values_u32 must have nnz entries",
        ));
    }

    let n_cells = col_ptr.len() - 1;
    let mut stats = CscStats {
        cell_libsize: Vec::with_capacity(if STATS { n_cells } else { 0 }),
        gene_totals: vec![0u64; if STATS { n_genes } else { 0 }],
        gene_n_cells: vec![0u32; if STATS { n_genes } else { 0 }],
    };

    for obs in 0..n_cells {
        if col_ptr[obs] > col_ptr[obs + 1] {
            return Err(format_error(path, "col_ptr must be monotonic"));
        }
        // col_ptr is monotone and ends at nnz (checked above), so both
        // entries fit in usize once `end <= nnz` holds.
        if col_ptr[obs + 1] > nnz as u64 {
            return Err(format_error(path, "col_ptr entry exceeds nnz"));
        }
        let start = col_ptr[obs] as usize;
        let end = col_ptr[obs + 1] as usize;

        let mut prev: Option<u32> = None;
        let mut libsize = 0u64;
        for (&row, &value) in row_idx[start..end].iter().zip(&values_u32[start..end]) {
            if row as usize >= n_genes {
                return Err(format_error(path, "row_idx out of bounds"));
            }
            if let Some(last) = prev
                && row <= last
            {
                return Err(format_error(
                    path,
                    "row_idx must be strictly increasing inside each column",
                ));
            }
            if value == 0 {
                return Err(format_error(
                    path,
                    "values_u32 must not contain explicit zeros",
                ));
            }
            prev = Some(row);
            if STATS {
                libsize += u64::from(value);
                stats.gene_totals[row as usize] += u64::from(value);
                stats.gene_n_cells[row as usize] += 1;
            }
        }
        if STATS {
            stats.cell_libsize.push(libsize);
        }
    }

    Ok(stats)
}
