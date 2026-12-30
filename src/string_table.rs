//! Length-prefixed UTF-8 string table shared by both cache formats.
//!
//! Layout (all little-endian):
//!
//! ```text
//! u32 count
//! u32 offsets[count + 1]   // byte offsets into blob, offsets[0] == 0
//! u8  blob[offsets[count]] // concatenated UTF-8 strings, no separators
//! ```
//!
//! [`StringTableView`] validates a table once (offsets, UTF-8, char
//! boundaries) without allocating and then serves `&str` slices straight
//! from the mapping, so a table of millions of barcodes costs no per-entry
//! allocation.

use std::fmt;

use crate::bytes::read_u32;

fn blob_start(count: usize) -> Option<usize> {
    count.checked_add(2)?.checked_mul(4)
}

/// Encode `strings` into a table. Fails when the blob exceeds `u32` range.
pub(crate) fn encode_string_table(strings: &[String]) -> Result<Vec<u8>, String> {
    let count = u32::try_from(strings.len()).map_err(|_| "string table count exceeds u32 range")?;
    let total_bytes = strings
        .iter()
        .try_fold(0usize, |sum, s| sum.checked_add(s.len()))
        .filter(|&len| u32::try_from(len).is_ok())
        .ok_or("string table exceeds u32 range")?;
    let size = blob_start(strings.len())
        .and_then(|n| n.checked_add(total_bytes))
        .ok_or("string table size overflow")?;
    let mut out = Vec::new();
    out.try_reserve_exact(size)
        .map_err(|_| "cannot reserve string table")?;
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

/// Decode a whole table into owned strings (for small tables such as
/// provenance). See [`StringTableView`] for the zero-copy path.
pub(crate) fn parse_string_table(
    table: &[u8],
    expected_count: Option<usize>,
    field_name: &str,
) -> Result<Vec<String>, String> {
    StringTableView::validate(table, expected_count, field_name).map(|v| v.to_vec())
}

/// Zero-copy view of a validated string table.
///
/// Obtained from the cache accessors (`genes()`, `barcodes()`, ...). The
/// table is validated once when the file is opened; views are rebuilt in
/// O(1) from the stored byte range on every call.
#[derive(Clone, Copy)]
pub struct StringTableView<'a> {
    /// `offsets[count + 1]` as raw little-endian bytes.
    offsets: &'a [u8],
    blob: &'a [u8],
}

impl<'a> StringTableView<'a> {
    /// Validate a table that occupies exactly `table`: entry count, monotone
    /// in-bounds offsets, UTF-8 blob and every offset on a char boundary.
    pub(crate) fn validate(
        table: &'a [u8],
        expected_count: Option<usize>,
        field_name: &str,
    ) -> Result<Self, String> {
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
        let blob_offset =
            blob_start(count).ok_or_else(|| format!("{field_name} offsets overflow"))?;
        if table.len() < blob_offset {
            return Err(format!("{field_name} offsets truncated"));
        }
        let offsets = &table[4..blob_offset];
        let blob = &table[blob_offset..];
        let blob_str =
            std::str::from_utf8(blob).map_err(|_| format!("{field_name} utf8 decode error"))?;

        let mut prev = 0usize;
        for i in 0..=count {
            let off = read_u32(offsets, i * 4) as usize;
            if (i == 0 && off != 0)
                || off < prev
                || off > blob.len()
                || !blob_str.is_char_boundary(off)
            {
                return Err(format!("{field_name} offsets out of bounds"));
            }
            prev = off;
        }
        if prev != blob.len() {
            return Err(format!("{field_name} blob length mismatch"));
        }
        Ok(Self { offsets, blob })
    }

    /// Rebuild a view over bytes that [`validate`](Self::validate) accepted
    /// earlier. O(1); no checks are repeated.
    pub(crate) fn from_validated(table: &'a [u8]) -> Self {
        let count = read_u32(table, 0) as usize;
        let blob_offset = 4 + (count + 1) * 4;
        Self {
            offsets: &table[4..blob_offset],
            blob: &table[blob_offset..],
        }
    }

    /// Number of entries.
    pub fn len(&self) -> usize {
        self.offsets.len() / 4 - 1
    }

    /// Whether the table has no entries.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Entry `i`, or `None` when out of range.
    pub fn get(&self, i: usize) -> Option<&'a str> {
        if i >= self.len() {
            return None;
        }
        let start = read_u32(self.offsets, i * 4) as usize;
        let end = read_u32(self.offsets, (i + 1) * 4) as usize;
        Some(std::str::from_utf8(&self.blob[start..end]).expect("validated at open"))
    }

    /// Iterate over the entries in order.
    pub fn iter(&self) -> Iter<'a> {
        Iter {
            table: *self,
            front: 0,
            back: self.len(),
        }
    }

    /// Copy every entry into owned strings.
    pub fn to_vec(&self) -> Vec<String> {
        self.iter().map(str::to_owned).collect()
    }
}

impl<'a> std::ops::Index<usize> for StringTableView<'a> {
    type Output = str;

    fn index(&self, i: usize) -> &str {
        self.get(i).expect("string table index out of range")
    }
}

impl<'a> IntoIterator for StringTableView<'a> {
    type Item = &'a str;
    type IntoIter = Iter<'a>;

    fn into_iter(self) -> Iter<'a> {
        self.iter()
    }
}

impl<'a> IntoIterator for &StringTableView<'a> {
    type Item = &'a str;
    type IntoIter = Iter<'a>;

    fn into_iter(self) -> Iter<'a> {
        self.iter()
    }
}

/// Iterator over the entries of a [`StringTableView`].
#[derive(Clone)]
pub struct Iter<'a> {
    table: StringTableView<'a>,
    front: usize,
    back: usize,
}

impl<'a> Iterator for Iter<'a> {
    type Item = &'a str;

    fn next(&mut self) -> Option<&'a str> {
        if self.front >= self.back {
            return None;
        }
        let item = self.table.get(self.front);
        self.front += 1;
        item
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        let n = self.back - self.front;
        (n, Some(n))
    }
}

impl ExactSizeIterator for Iter<'_> {}

impl DoubleEndedIterator for Iter<'_> {
    fn next_back(&mut self) -> Option<Self::Item> {
        if self.front >= self.back {
            return None;
        }
        self.back -= 1;
        self.table.get(self.back)
    }
}

impl<T: AsRef<str>> PartialEq<[T]> for StringTableView<'_> {
    fn eq(&self, other: &[T]) -> bool {
        self.len() == other.len() && self.iter().zip(other).all(|(a, b)| a == b.as_ref())
    }
}

impl<T: AsRef<str>> PartialEq<&[T]> for StringTableView<'_> {
    fn eq(&self, other: &&[T]) -> bool {
        *self == **other
    }
}

impl<T: AsRef<str>> PartialEq<Vec<T>> for StringTableView<'_> {
    fn eq(&self, other: &Vec<T>) -> bool {
        *self == other.as_slice()
    }
}

impl fmt::Debug for StringTableView<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let mut list = f.debug_list();
        for (i, s) in self.iter().enumerate() {
            if i == 8 {
                list.entry(&format_args!("... {} more", self.len() - 8));
                break;
            }
            list.entry(&s);
        }
        list.finish()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roundtrip_including_empty_strings() {
        let strings = vec!["MT-ND1".to_string(), String::new(), "ß".to_string()];
        let table = encode_string_table(&strings).unwrap();
        let view = StringTableView::validate(&table, Some(3), "t").unwrap();
        assert_eq!(view.len(), 3);
        assert_eq!(view.get(1), Some(""));
        assert_eq!(&view[2], "ß");
        assert_eq!(view.get(3), None);
        assert!(view == strings);
        assert_eq!(view.to_vec(), strings);
        assert_eq!(view.iter().rev().collect::<Vec<_>>(), ["ß", "", "MT-ND1"]);
        assert_eq!(parse_string_table(&table, None, "t").unwrap(), strings);
        assert!(StringTableView::validate(&table, Some(2), "t").is_err());
        assert_eq!(StringTableView::from_validated(&table).to_vec(), strings);
    }

    #[test]
    fn rejects_truncated_invalid_utf8_and_split_char() {
        let strings = vec!["abc".to_string()];
        let table = encode_string_table(&strings).unwrap();
        assert!(StringTableView::validate(&table[..table.len() - 1], Some(1), "t").is_err());
        let mut bad = table.clone();
        let blob_start = bad.len() - 3;
        bad[blob_start] = 0xFF;
        assert!(StringTableView::validate(&bad, Some(1), "t").is_err());

        // "ß" is two bytes; an offset of 1 splits it.
        let strings = vec!["ß".to_string(), "x".to_string()];
        let mut table = encode_string_table(&strings).unwrap();
        table[8..12].copy_from_slice(&1u32.to_le_bytes());
        assert!(StringTableView::validate(&table, Some(2), "t").is_err());

        // Non-monotone offsets: offsets[2] = 1 < offsets[1] = 2.
        let mut table = encode_string_table(&strings).unwrap();
        table[12..16].copy_from_slice(&1u32.to_le_bytes());
        assert!(StringTableView::validate(&table, Some(2), "t").is_err());

        // Last offset short of the blob length.
        let mut table = encode_string_table(&strings).unwrap();
        table[12..16].copy_from_slice(&2u32.to_le_bytes());
        assert!(StringTableView::validate(&table, Some(2), "t").is_err());
    }
}
