//! Length-prefixed UTF-8 string table shared by both cache formats.
//!
//! Layout (all little-endian):
//!
//! ```text
//! u32 count
//! u32 offsets[count + 1]   // byte offsets into blob, offsets[0] == 0
//! u8  blob[offsets[count]] // concatenated UTF-8 strings, no separators
//! ```

use crate::bytes::read_u32;

/// Encode `strings` into a table. Fails when the blob exceeds `u32` range.
pub(crate) fn encode_string_table(strings: &[String]) -> Result<Vec<u8>, String> {
    let count = u32::try_from(strings.len()).map_err(|_| "string table count exceeds u32 range")?;
    let total_bytes: usize = strings.iter().map(|s| s.len()).sum();
    let mut out = Vec::with_capacity(4 + (strings.len() + 1) * 4 + total_bytes);
    out.extend_from_slice(&count.to_le_bytes());

    let mut blob: Vec<u8> = Vec::with_capacity(total_bytes);
    let mut offsets: Vec<u32> = Vec::with_capacity(strings.len() + 1);
    offsets.push(0);
    for s in strings {
        blob.extend_from_slice(s.as_bytes());
        let next = u32::try_from(blob.len()).map_err(|_| "string table exceeds u32 range")?;
        offsets.push(next);
    }
    for off in offsets {
        out.extend_from_slice(&off.to_le_bytes());
    }
    out.extend_from_slice(&blob);

    Ok(out)
}

/// Decode a table that occupies exactly `table`. When `expected_count` is
/// given the entry count must match it.
pub(crate) fn parse_string_table(
    table: &[u8],
    expected_count: Option<usize>,
    field_name: &str,
) -> Result<Vec<String>, String> {
    if table.len() < 8 {
        return Err(format!("{field_name} table too small"));
    }

    let count = read_u32(table, 0) as usize;
    if let Some(expected) = expected_count
        && count != expected
    {
        return Err(format!(
            "{field_name} count mismatch: expected {expected}, got {count}"
        ));
    }

    let offsets_len = (count + 1)
        .checked_mul(4)
        .ok_or_else(|| format!("{field_name} offsets overflow"))?;
    let blob_offset = 4 + offsets_len;
    if table.len() < blob_offset {
        return Err(format!("{field_name} offsets truncated"));
    }

    let blob_len = read_u32(table, 4 + count * 4) as usize;
    if blob_offset + blob_len != table.len() {
        return Err(format!("{field_name} blob length mismatch"));
    }

    let mut out = Vec::with_capacity(count);
    for i in 0..count {
        let start = read_u32(table, 4 + i * 4) as usize;
        let end = read_u32(table, 4 + (i + 1) * 4) as usize;
        if start > end || end > blob_len {
            return Err(format!("{field_name} offsets out of bounds"));
        }
        let s = std::str::from_utf8(&table[blob_offset + start..blob_offset + end])
            .map_err(|_| format!("{field_name} utf8 decode error"))?;
        out.push(s.to_string());
    }

    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roundtrip_including_empty_strings() {
        let strings = vec!["MT-ND1".to_string(), String::new(), "ß".to_string()];
        let table = encode_string_table(&strings).unwrap();
        assert_eq!(parse_string_table(&table, Some(3), "t").unwrap(), strings);
        assert_eq!(parse_string_table(&table, None, "t").unwrap(), strings);
        assert!(parse_string_table(&table, Some(2), "t").is_err());
    }

    #[test]
    fn rejects_truncated_and_invalid_utf8() {
        let strings = vec!["abc".to_string()];
        let table = encode_string_table(&strings).unwrap();
        assert!(parse_string_table(&table[..table.len() - 1], Some(1), "t").is_err());
        let mut bad = table.clone();
        let blob_start = bad.len() - 3;
        bad[blob_start] = 0xFF;
        assert!(parse_string_table(&bad, Some(1), "t").is_err());
    }
}
