//! Little-endian byte helpers and zero-copy slice views shared by both formats.

use std::io::{Seek, SeekFrom, Write};
use std::ops::Range;

use memmap2::Mmap;

/// Every section starts on a 64-byte boundary.
pub(crate) const ALIGNMENT: usize = 64;
pub(crate) const ZERO_PAD: [u8; ALIGNMENT] = [0u8; ALIGNMENT];

#[cfg(not(target_endian = "little"))]
compile_error!("kira-shared-sc-cache requires a little-endian host (see CACHE_FILE.md)");

/// POD scalar types whose in-memory bytes equal the on-disk little-endian layout.
pub(crate) trait LeBytes: Copy {}
impl LeBytes for u32 {}
impl LeBytes for u64 {}
impl LeBytes for f32 {}

/// View a slice of POD scalars as raw little-endian bytes.
pub(crate) fn le_bytes<T: LeBytes>(data: &[T]) -> &[u8] {
    let byte_len = std::mem::size_of_val(data);
    // SAFETY: T is a POD scalar (LeBytes is sealed to u32/u64/f32); on a
    // little-endian host its bytes already match the on-disk layout, and
    // `byte_len` is exactly the slice's size in bytes.
    unsafe { std::slice::from_raw_parts(data.as_ptr().cast::<u8>(), byte_len) }
}

/// Reinterpret a validated byte range of the mapping as a `&[T]` slice.
///
/// # Safety
///
/// `range` must lie inside `mmap`, start on an `align_of::<T>()` boundary
/// and have a length that is a multiple of `size_of::<T>()`. Every bit
/// pattern must be a valid `T` (true for the `LeBytes` scalars).
pub(crate) unsafe fn section_slice<'a, T: LeBytes>(
    mmap: &'a Mmap,
    range: &Range<usize>,
) -> &'a [T] {
    let bytes = &mmap[range.clone()];
    debug_assert_eq!((bytes.as_ptr() as usize) % std::mem::align_of::<T>(), 0);
    debug_assert_eq!(bytes.len() % std::mem::size_of::<T>(), 0);
    // SAFETY: guaranteed by the caller contract above.
    unsafe {
        std::slice::from_raw_parts(
            bytes.as_ptr().cast::<T>(),
            bytes.len() / std::mem::size_of::<T>(),
        )
    }
}

/// Convert an on-disk `u64` size or offset to `usize`, failing instead of
/// truncating on hosts whose address space is narrower than the value.
pub(crate) fn to_usize(value: u64, what: &str) -> Result<usize, String> {
    usize::try_from(value)
        .map_err(|_| format!("{what} {value} exceeds the address space of this host"))
}

/// Bounds-check `offset..offset + len` against `bytes` and return the range.
pub(crate) fn check_range(
    bytes: &[u8],
    offset: usize,
    len: usize,
    field_name: &str,
) -> Result<Range<usize>, String> {
    let end = offset
        .checked_add(len)
        .ok_or_else(|| format!("{field_name} range overflow"))?;
    if end > bytes.len() {
        return Err(format!("{field_name} section out of bounds"));
    }
    Ok(offset..end)
}

/// `offset + len` rounded up to the next section boundary, with overflow check.
pub(crate) fn aligned_end(offset: usize, len: usize) -> Option<usize> {
    offset
        .checked_add(len)
        .and_then(|end| end.checked_next_multiple_of(ALIGNMENT))
}

pub(crate) fn write_at<W: Write + Seek>(
    writer: &mut W,
    offset: usize,
    data: &[u8],
) -> std::io::Result<()> {
    writer.seek(SeekFrom::Start(offset as u64))?;
    writer.write_all(data)
}

#[inline]
pub(crate) fn write_u16(buf: &mut [u8], offset: usize, value: u16) {
    buf[offset..offset + 2].copy_from_slice(&value.to_le_bytes());
}

#[inline]
pub(crate) fn write_u32(buf: &mut [u8], offset: usize, value: u32) {
    buf[offset..offset + 4].copy_from_slice(&value.to_le_bytes());
}

#[inline]
pub(crate) fn write_u64(buf: &mut [u8], offset: usize, value: u64) {
    buf[offset..offset + 8].copy_from_slice(&value.to_le_bytes());
}

#[inline]
pub(crate) fn write_f32(buf: &mut [u8], offset: usize, value: f32) {
    buf[offset..offset + 4].copy_from_slice(&value.to_le_bytes());
}

#[inline]
pub(crate) fn read_u16(buf: &[u8], offset: usize) -> u16 {
    let mut arr = [0u8; 2];
    arr.copy_from_slice(&buf[offset..offset + 2]);
    u16::from_le_bytes(arr)
}

#[inline]
pub(crate) fn read_u32(buf: &[u8], offset: usize) -> u32 {
    let mut arr = [0u8; 4];
    arr.copy_from_slice(&buf[offset..offset + 4]);
    u32::from_le_bytes(arr)
}

#[inline]
pub(crate) fn read_u64(buf: &[u8], offset: usize) -> u64 {
    let mut arr = [0u8; 8];
    arr.copy_from_slice(&buf[offset..offset + 8]);
    u64::from_le_bytes(arr)
}

#[inline]
pub(crate) fn read_f32(buf: &[u8], offset: usize) -> f32 {
    let mut arr = [0u8; 4];
    arr.copy_from_slice(&buf[offset..offset + 4]);
    f32::from_le_bytes(arr)
}
