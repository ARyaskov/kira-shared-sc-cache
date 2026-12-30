use super::*;

/// Canonical placement of the v2 sections.
pub(super) struct Layout {
    pub(super) values_bytes: usize,
    pub(super) gene_names_offset: usize,
    pub(super) sample_names_offset: usize,
    pub(super) feature_ids_offset: usize,
    pub(super) file_bytes: usize,
}

pub(super) fn canonical_layout(
    path: &Path,
    values_len: usize,
    value_width: usize,
    gene_names_bytes: Option<usize>,
    sample_names_bytes: Option<usize>,
    feature_ids_bytes: Option<usize>,
) -> Result<Layout, ExprBinError> {
    let overflow = || format_error(path, "section layout overflows usize");
    let values_bytes = values_len.checked_mul(value_width).ok_or_else(overflow)?;
    let mut end = HEADER_LEN_V2
        .checked_add(values_bytes)
        .ok_or_else(overflow)?;
    let mut place = |bytes: Option<usize>| -> Result<usize, ExprBinError> {
        match bytes {
            None => Ok(0),
            Some(len) => {
                let offset = end
                    .checked_next_multiple_of(ALIGNMENT)
                    .ok_or_else(overflow)?;
                end = offset.checked_add(len).ok_or_else(overflow)?;
                Ok(offset)
            }
        }
    };
    let gene_names_offset = place(gene_names_bytes)?;
    let sample_names_offset = place(sample_names_bytes)?;
    let feature_ids_offset = place(feature_ids_bytes)?;
    Ok(Layout {
        feature_ids_offset,
        values_bytes,
        gene_names_offset,
        sample_names_offset,
        file_bytes: end,
    })
}
