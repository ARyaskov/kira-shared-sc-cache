use std::fs::File;
use std::io::{BufWriter, Seek, SeekFrom, Write};
use std::ops::Range;
use std::path::{Path, PathBuf};

use memmap2::Mmap;
use thiserror::Error;

const HEADER_SIZE: usize = 256;
const ALIGNMENT: usize = 64;
const MAGIC: &[u8; 4] = b"KORG";
const VERSION_MAJOR: u16 = 1;
const VERSION_MINOR: u16 = 0;
const ENDIAN_TAG: u32 = 0x1234_5678;
const CRC64_ECMA_POLY: u64 = 0x42F0_E1EB_A9EA_3693;

const WRITE_BUF: usize = 1 << 20;

#[derive(Debug, Error)]
pub enum SharedCacheError {
    #[error("I/O error in {path:?}: {source}")]
    Io {
        path: PathBuf,
        source: std::io::Error,
    },
    #[error("cache format error in {path:?}: {message}")]
    Format { path: PathBuf, message: String },
}

/// Memory-mapped, validated view of a `kira-organelle.bin` file.
///
/// All fields are private: the zero-copy accessors below build slices from
/// byte ranges that were validated once in [`mmap_shared_cache`], so the
/// invariants cannot be broken after construction.
#[derive(Debug)]
pub struct SharedCacheMmap {
    mmap: Mmap,
    n_genes: usize,
    n_cells: usize,
    nnz: usize,
    genes: Vec<String>,
    barcodes: Vec<String>,
    col_ptr_range: Range<usize>,
    row_idx_range: Range<usize>,
    values_u32_range: Range<usize>,
}

impl SharedCacheMmap {
    /// Number of genes (matrix rows).
    pub fn n_genes(&self) -> usize {
        self.n_genes
    }

    /// Number of cells (matrix columns).
    pub fn n_cells(&self) -> usize {
        self.n_cells
    }

    /// Number of structural non-zeros.
    pub fn nnz(&self) -> usize {
        self.nnz
    }

    /// Gene identifiers, one per row.
    pub fn genes(&self) -> &[String] {
        &self.genes
    }

    /// Cell barcodes, one per column.
    pub fn barcodes(&self) -> &[String] {
        &self.barcodes
    }

    /// CSC column pointers, `n_cells + 1` entries.
    pub fn col_ptr(&self) -> &[u64] {
        // SAFETY: the range was bounds-checked against the mapping and starts
        // on a 64-byte boundary (canonical layout), so it is in bounds and
        // u64-aligned; private fields keep the invariant after construction.
        unsafe { section_slice::<u64>(&self.mmap, &self.col_ptr_range) }
    }

    /// CSC row indices, `nnz` entries.
    pub fn row_idx(&self) -> &[u32] {
        // SAFETY: see `col_ptr`.
        unsafe { section_slice::<u32>(&self.mmap, &self.row_idx_range) }
    }

    /// Raw UMI counts, `nnz` entries, parallel to `row_idx`.
    pub fn values_u32(&self) -> &[u32] {
        // SAFETY: see `col_ptr`.
        unsafe { section_slice::<u32>(&self.mmap, &self.values_u32_range) }
    }
}

/// Reinterpret a validated byte range of the mapping as a `&[T]` slice.
///
/// # Safety
///
/// `range` must lie inside `mmap`, start on an `align_of::<T>()` boundary
/// and have a length that is a multiple of `size_of::<T>()`. `T` must be a
/// plain-old-data integer type whose in-memory layout equals the on-disk
/// little-endian layout (this crate compiles only on little-endian hosts).
unsafe fn section_slice<'a, T>(mmap: &'a Mmap, range: &Range<usize>) -> &'a [T] {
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

#[derive(Debug, Clone)]
pub struct SharedCacheOwned {
    pub path: PathBuf,
    pub n_genes: u64,
    pub n_cells: u64,
    pub nnz: u64,
    pub genes: Vec<String>,
    pub barcodes: Vec<String>,
    pub col_ptr: Vec<u64>,
    pub row_idx: Vec<u32>,
    pub values_u32: Vec<u32>,
}

pub struct SharedCacheWriteInput<'a> {
    pub genes: &'a [String],
    pub barcodes: &'a [String],
    pub col_ptr: &'a [u64],
    pub row_idx: &'a [u32],
    pub values_u32: &'a [u32],
}

pub fn validate_dimensions(path: &Path) -> Result<(u64, u64), SharedCacheError> {
    let mapped = mmap_shared_cache(path)?;
    Ok((mapped.n_genes as u64, mapped.n_cells as u64))
}

pub fn read_shared_cache_owned(path: &Path) -> Result<SharedCacheOwned, SharedCacheError> {
    let mapped = mmap_shared_cache(path)?;
    let col_ptr = mapped.col_ptr().to_vec();
    let row_idx = mapped.row_idx().to_vec();
    let values_u32 = mapped.values_u32().to_vec();
    Ok(SharedCacheOwned {
        path: path.to_path_buf(),
        n_genes: mapped.n_genes as u64,
        n_cells: mapped.n_cells as u64,
        nnz: mapped.nnz as u64,
        genes: mapped.genes,
        barcodes: mapped.barcodes,
        col_ptr,
        row_idx,
        values_u32,
    })
}

pub fn mmap_shared_cache(path: &Path) -> Result<SharedCacheMmap, SharedCacheError> {
    let file = File::open(path).map_err(|source| SharedCacheError::Io {
        path: path.to_path_buf(),
        source,
    })?;
    let metadata = file.metadata().map_err(|source| SharedCacheError::Io {
        path: path.to_path_buf(),
        source,
    })?;
    if metadata.len() < HEADER_SIZE as u64 {
        return Err(format_error(path, "file too small"));
    }

    let mmap = unsafe {
        Mmap::map(&file).map_err(|source| SharedCacheError::Io {
            path: path.to_path_buf(),
            source,
        })?
    };
    #[cfg(unix)]
    {
        let _ = mmap.advise(memmap2::Advice::Sequential);
    }

    let header = &mmap[..HEADER_SIZE];
    validate_header(path, header, metadata.len() as usize)?;

    let n_genes = read_u64(header, 16) as usize;
    let n_cells = read_u64(header, 24) as usize;
    let nnz = read_u64(header, 32) as usize;

    let genes_table_offset = read_u64(header, 40) as usize;
    let genes_table_bytes = read_u64(header, 48) as usize;
    let barcodes_table_offset = read_u64(header, 56) as usize;
    let barcodes_table_bytes = read_u64(header, 64) as usize;
    let col_ptr_offset = read_u64(header, 72) as usize;
    let row_idx_offset = read_u64(header, 80) as usize;
    let values_u32_offset = read_u64(header, 88) as usize;

    let layout = canonical_layout(path, n_cells, nnz, genes_table_bytes, barcodes_table_bytes)?;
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
    if layout.file_bytes != mmap.len() {
        return Err(format_error(
            path,
            "file_bytes does not match canonical section layout",
        ));
    }

    let genes = parse_string_table(
        path,
        &mmap,
        layout.genes_table_offset,
        genes_table_bytes,
        n_genes,
        "genes",
    )?;
    let barcodes = parse_string_table(
        path,
        &mmap,
        layout.barcodes_table_offset,
        barcodes_table_bytes,
        n_cells,
        "barcodes",
    )?;

    let col_ptr_range = check_range(
        path,
        &mmap,
        layout.col_ptr_offset,
        layout.col_ptr_bytes,
        "col_ptr",
    )?;
    let row_idx_range = check_range(
        path,
        &mmap,
        layout.row_idx_offset,
        layout.row_idx_bytes,
        "row_idx",
    )?;
    let values_u32_range = check_range(
        path,
        &mmap,
        layout.values_u32_offset,
        layout.values_u32_bytes,
        "values_u32",
    )?;

    // SAFETY: ranges are in bounds, 64-byte aligned (canonical layout) and
    // sized as exact multiples of the element width.
    let col_ptr = unsafe { section_slice::<u64>(&mmap, &col_ptr_range) };
    let row_idx = unsafe { section_slice::<u32>(&mmap, &row_idx_range) };
    let values_u32 = unsafe { section_slice::<u32>(&mmap, &values_u32_range) };
    validate_csc(path, col_ptr, row_idx, n_genes, nnz)?;
    validate_values(path, values_u32)?;

    Ok(SharedCacheMmap {
        mmap,
        n_genes,
        n_cells,
        nnz,
        genes,
        barcodes,
        col_ptr_range,
        row_idx_range,
        values_u32_range,
    })
}

pub fn write_shared_cache(
    path: &Path,
    input: &SharedCacheWriteInput<'_>,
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
    validate_csc(path, input.col_ptr, input.row_idx, n_genes, nnz)?;
    validate_values(path, input.values_u32)?;

    let genes_table = encode_string_table(path, input.genes)?;
    let barcodes_table = encode_string_table(path, input.barcodes)?;

    let SectionLayout {
        genes_table_offset,
        barcodes_table_offset,
        col_ptr_offset,
        row_idx_offset,
        values_u32_offset,
        file_bytes,
        ..
    } = canonical_layout(path, n_cells, nnz, genes_table.len(), barcodes_table.len())?;

    let mut header = [0u8; HEADER_SIZE];
    header[0..4].copy_from_slice(MAGIC);
    write_u16(&mut header, 4, VERSION_MAJOR);
    write_u16(&mut header, 6, VERSION_MINOR);
    write_u32(&mut header, 8, ENDIAN_TAG);
    write_u32(&mut header, 12, HEADER_SIZE as u32);
    write_u64(&mut header, 16, n_genes as u64);
    write_u64(&mut header, 24, n_cells as u64);
    write_u64(&mut header, 32, nnz as u64);
    write_u64(&mut header, 40, genes_table_offset as u64);
    write_u64(&mut header, 48, genes_table.len() as u64);
    write_u64(&mut header, 56, barcodes_table_offset as u64);
    write_u64(&mut header, 64, barcodes_table.len() as u64);
    write_u64(&mut header, 72, col_ptr_offset as u64);
    write_u64(&mut header, 80, row_idx_offset as u64);
    write_u64(&mut header, 88, values_u32_offset as u64);
    write_u64(&mut header, 96, 0);
    write_u64(&mut header, 104, 0);
    write_u64(&mut header, 112, file_bytes as u64);
    write_u64(&mut header, 128, 0);
    let crc = crc64_ecma(&header);
    write_u64(&mut header, 120, crc);

    let file = File::create(path).map_err(|source| SharedCacheError::Io {
        path: path.to_path_buf(),
        source,
    })?;
    file.set_len(file_bytes as u64)
        .map_err(|source| SharedCacheError::Io {
            path: path.to_path_buf(),
            source,
        })?;
    let mut writer = BufWriter::with_capacity(WRITE_BUF, file);

    write_at(&mut writer, 0, &header, path)?;
    write_at(&mut writer, genes_table_offset, &genes_table, path)?;
    write_at(&mut writer, barcodes_table_offset, &barcodes_table, path)?;

    write_slice_le::<u64>(&mut writer, col_ptr_offset, input.col_ptr, path)?;
    write_slice_le::<u32>(&mut writer, row_idx_offset, input.row_idx, path)?;
    write_slice_le::<u32>(&mut writer, values_u32_offset, input.values_u32, path)?;

    let file = writer.into_inner().map_err(|err| SharedCacheError::Io {
        path: path.to_path_buf(),
        source: err.into_error(),
    })?;
    file.sync_all().map_err(|source| SharedCacheError::Io {
        path: path.to_path_buf(),
        source,
    })?;

    Ok(())
}

fn validate_header(path: &Path, header: &[u8], file_len: usize) -> Result<(), SharedCacheError> {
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

    let file_bytes = read_u64(header, 112) as usize;
    if file_bytes != file_len {
        return Err(format_error(path, "file_bytes mismatch"));
    }

    let n_blocks = read_u64(header, 96);
    let blocks_offset = read_u64(header, 104);
    let data_crc64 = read_u64(header, 128);
    if n_blocks != 0 || blocks_offset != 0 || data_crc64 != 0 {
        return Err(format_error(
            path,
            "v1 requires n_blocks=0, blocks_offset=0, data_crc64=0",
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

    // Section placement is verified against the canonical layout by the caller.
    Ok(())
}

/// Absolute byte offsets of every section, derived from section sizes alone.
///
/// The layout is normative (see CACHE_FILE.md §3): writer and reader share
/// this function, so overlapping, reordered or padded-out sections are
/// rejected on read. A zero-length trailing section may start at `file_bytes`.
struct SectionLayout {
    genes_table_offset: usize,
    barcodes_table_offset: usize,
    col_ptr_offset: usize,
    col_ptr_bytes: usize,
    row_idx_offset: usize,
    row_idx_bytes: usize,
    values_u32_offset: usize,
    values_u32_bytes: usize,
    file_bytes: usize,
}

fn canonical_layout(
    path: &Path,
    n_cells: usize,
    nnz: usize,
    genes_table_bytes: usize,
    barcodes_table_bytes: usize,
) -> Result<SectionLayout, SharedCacheError> {
    let overflow = || format_error(path, "section layout overflows usize");
    let aligned_end = |offset: usize, len: usize| {
        offset
            .checked_add(len)
            .and_then(|end| end.checked_next_multiple_of(ALIGNMENT))
            .ok_or_else(overflow)
    };

    let col_ptr_bytes = n_cells
        .checked_add(1)
        .and_then(|n| n.checked_mul(8))
        .ok_or_else(overflow)?;
    let row_idx_bytes = nnz.checked_mul(4).ok_or_else(overflow)?;
    let values_u32_bytes = row_idx_bytes;

    let genes_table_offset = aligned_end(0, HEADER_SIZE)?;
    let barcodes_table_offset = aligned_end(genes_table_offset, genes_table_bytes)?;
    let col_ptr_offset = aligned_end(barcodes_table_offset, barcodes_table_bytes)?;
    let row_idx_offset = aligned_end(col_ptr_offset, col_ptr_bytes)?;
    let values_u32_offset = aligned_end(row_idx_offset, row_idx_bytes)?;
    let file_bytes = values_u32_offset
        .checked_add(values_u32_bytes)
        .ok_or_else(overflow)?;

    Ok(SectionLayout {
        genes_table_offset,
        barcodes_table_offset,
        col_ptr_offset,
        col_ptr_bytes,
        row_idx_offset,
        row_idx_bytes,
        values_u32_offset,
        values_u32_bytes,
        file_bytes,
    })
}

fn validate_csc(
    path: &Path,
    col_ptr: &[u64],
    row_idx: &[u32],
    n_genes: usize,
    nnz: usize,
) -> Result<(), SharedCacheError> {
    if col_ptr.is_empty() {
        return Err(format_error(path, "col_ptr must not be empty"));
    }
    if col_ptr[0] != 0 {
        return Err(format_error(path, "col_ptr[0] must be 0"));
    }
    if *col_ptr.last().unwrap_or(&0) as usize != nnz {
        return Err(format_error(path, "col_ptr[n_cells] must equal nnz"));
    }

    for obs in 0..(col_ptr.len() - 1) {
        if col_ptr[obs] > col_ptr[obs + 1] {
            return Err(format_error(path, "col_ptr must be monotonic"));
        }
        let start = col_ptr[obs] as usize;
        let end = col_ptr[obs + 1] as usize;
        if end > nnz {
            return Err(format_error(path, "col_ptr entry exceeds nnz"));
        }

        let mut prev: Option<u32> = None;
        for &row in &row_idx[start..end] {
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
            prev = Some(row);
        }
    }

    Ok(())
}

/// Canonical CSC stores only structural non-zeros: an explicit zero would
/// inflate per-cell "detected genes" derived from `col_ptr` deltas.
fn validate_values(path: &Path, values_u32: &[u32]) -> Result<(), SharedCacheError> {
    if values_u32.contains(&0) {
        return Err(format_error(
            path,
            "values_u32 must not contain explicit zeros",
        ));
    }
    Ok(())
}

fn parse_string_table(
    path: &Path,
    bytes: &[u8],
    offset: usize,
    table_bytes: usize,
    expected_count: usize,
    field_name: &str,
) -> Result<Vec<String>, SharedCacheError> {
    check_range(path, bytes, offset, table_bytes, field_name)?;

    let table = &bytes[offset..offset + table_bytes];
    if table.len() < 8 {
        return Err(format_error(path, &format!("{field_name} table too small")));
    }

    let count = read_u32(table, 0) as usize;
    if count != expected_count {
        return Err(format_error(
            path,
            &format!("{field_name} count mismatch: expected {expected_count}, got {count}"),
        ));
    }

    let offsets_len = (count + 1)
        .checked_mul(4)
        .ok_or_else(|| format_error(path, &format!("{field_name} offsets overflow")))?;
    let blob_offset = 4 + offsets_len;
    if table.len() < blob_offset {
        return Err(format_error(
            path,
            &format!("{field_name} offsets truncated"),
        ));
    }

    let blob_len = read_u32(table, 4 + count * 4) as usize;
    if blob_offset + blob_len != table.len() {
        return Err(format_error(
            path,
            &format!("{field_name} blob length mismatch"),
        ));
    }

    let mut out = Vec::with_capacity(count);
    for i in 0..count {
        let start = read_u32(table, 4 + i * 4) as usize;
        let end = read_u32(table, 4 + (i + 1) * 4) as usize;
        if start > end || end > blob_len {
            return Err(format_error(
                path,
                &format!("{field_name} offsets out of bounds"),
            ));
        }
        let s = std::str::from_utf8(&table[blob_offset + start..blob_offset + end])
            .map_err(|_| format_error(path, &format!("{field_name} utf8 decode error")))?;
        out.push(s.to_string());
    }

    Ok(out)
}

fn encode_string_table(path: &Path, strings: &[String]) -> Result<Vec<u8>, SharedCacheError> {
    let total_bytes: usize = strings.iter().map(|s| s.len()).sum();
    let mut out = Vec::with_capacity(4 + (strings.len() + 1) * 4 + total_bytes);
    out.extend_from_slice(&(strings.len() as u32).to_le_bytes());

    let mut blob: Vec<u8> = Vec::with_capacity(total_bytes);
    let mut offsets: Vec<u32> = Vec::with_capacity(strings.len() + 1);
    offsets.push(0);
    for s in strings {
        blob.extend_from_slice(s.as_bytes());
        let next = u32::try_from(blob.len())
            .map_err(|_| format_error(path, "string table exceeds u32 range"))?;
        offsets.push(next);
    }
    for off in offsets {
        out.extend_from_slice(&off.to_le_bytes());
    }
    out.extend_from_slice(&blob);

    Ok(out)
}

fn check_range(
    path: &Path,
    bytes: &[u8],
    offset: usize,
    len: usize,
    field_name: &str,
) -> Result<Range<usize>, SharedCacheError> {
    let end = offset
        .checked_add(len)
        .ok_or_else(|| format_error(path, &format!("{field_name} range overflow")))?;
    if end > bytes.len() {
        return Err(format_error(
            path,
            &format!("{field_name} section out of bounds"),
        ));
    }
    Ok(offset..end)
}

fn write_at<W: Write + Seek>(
    writer: &mut W,
    offset: usize,
    data: &[u8],
    path: &Path,
) -> Result<(), SharedCacheError> {
    writer
        .seek(SeekFrom::Start(offset as u64))
        .map_err(|source| SharedCacheError::Io {
            path: path.to_path_buf(),
            source,
        })?;
    writer
        .write_all(data)
        .map_err(|source| SharedCacheError::Io {
            path: path.to_path_buf(),
            source,
        })
}

/// POD types that can be written as raw little-endian bytes.
trait LeBytes {}
impl LeBytes for u32 {}
impl LeBytes for u64 {}

fn write_slice_le<T: LeBytes>(
    writer: &mut BufWriter<File>,
    offset: usize,
    data: &[T],
    path: &Path,
) -> Result<(), SharedCacheError> {
    #[cfg(not(target_endian = "little"))]
    compile_error!("kira-shared-sc-cache requires a little-endian host (see CACHE_FILE.md)");

    let byte_len = std::mem::size_of_val(data);
    // SAFETY: u32/u64 are POD; LE host means the bytes already match the
    // on-disk layout.
    let bytes = unsafe { std::slice::from_raw_parts(data.as_ptr() as *const u8, byte_len) };
    write_at(writer, offset, bytes, path)
}

#[inline]
fn write_u16(header: &mut [u8], offset: usize, value: u16) {
    header[offset..offset + 2].copy_from_slice(&value.to_le_bytes());
}

#[inline]
fn write_u32(header: &mut [u8], offset: usize, value: u32) {
    header[offset..offset + 4].copy_from_slice(&value.to_le_bytes());
}

#[inline]
fn write_u64(header: &mut [u8], offset: usize, value: u64) {
    header[offset..offset + 8].copy_from_slice(&value.to_le_bytes());
}

#[inline]
fn read_u16(buf: &[u8], offset: usize) -> u16 {
    let mut arr = [0u8; 2];
    arr.copy_from_slice(&buf[offset..offset + 2]);
    u16::from_le_bytes(arr)
}

#[inline]
fn read_u32(buf: &[u8], offset: usize) -> u32 {
    let mut arr = [0u8; 4];
    arr.copy_from_slice(&buf[offset..offset + 4]);
    u32::from_le_bytes(arr)
}

#[inline]
fn read_u64(buf: &[u8], offset: usize) -> u64 {
    let mut arr = [0u8; 8];
    arr.copy_from_slice(&buf[offset..offset + 8]);
    u64::from_le_bytes(arr)
}

fn format_error(path: &Path, message: &str) -> SharedCacheError {
    SharedCacheError::Format {
        path: path.to_path_buf(),
        message: message.to_string(),
    }
}

// ─────────────────────────── CRC64-ECMA ───────────────────────────

static CRC_TABLE: std::sync::OnceLock<[u64; 256]> = std::sync::OnceLock::new();

fn crc_table() -> &'static [u64; 256] {
    CRC_TABLE.get_or_init(|| {
        let mut table = [0u64; 256];
        let mut byte = 0usize;
        while byte < 256 {
            let mut crc = (byte as u64) << 56;
            let mut bit = 0;
            while bit < 8 {
                if crc & 0x8000_0000_0000_0000 != 0 {
                    crc = (crc << 1) ^ CRC64_ECMA_POLY;
                } else {
                    crc <<= 1;
                }
                bit += 1;
            }
            table[byte] = crc;
            byte += 1;
        }
        table
    })
}

/// CRC64-ECMA: poly=0x42F0_E1EB_A9EA_3693, init=0, no reflection, no XOR-out.
pub fn crc64_ecma(bytes: &[u8]) -> u64 {
    let table = crc_table();
    let mut crc = 0u64;
    for &b in bytes {
        let idx = ((crc >> 56) as u8) ^ b;
        crc = (crc << 8) ^ table[idx as usize];
    }
    crc
}

#[cfg(test)]
fn bitwise_crc64_ecma(bytes: &[u8]) -> u64 {
    let mut crc = 0u64;
    for &byte in bytes {
        crc ^= (byte as u64) << 56;
        for _ in 0..8 {
            if (crc & 0x8000_0000_0000_0000) != 0 {
                crc = (crc << 1) ^ CRC64_ECMA_POLY;
            } else {
                crc <<= 1;
            }
        }
    }
    crc
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn crc64_table_matches_bitwise() {
        let samples: &[&[u8]] = &[
            b"",
            b"x",
            b"123456789",
            b"The quick brown fox jumps over the lazy dog",
            &[0u8; 256],
        ];
        for s in samples {
            assert_eq!(crc64_ecma(s), bitwise_crc64_ecma(s), "input={s:?}");
        }
    }
}
