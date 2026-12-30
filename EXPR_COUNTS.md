# Dense expression counts

The floating-point version 2 layout remains available through
`write_expr_bin_with_metadata` and `mmap_expr_bin`. Observed raw counts in this
layout must be nonnegative integers through 2^24. Count estimates may be
fractional and use the `EstimatedCounts` descriptor (kind 5). Size-factor
normalized values and count estimates must be finite and nonnegative.
Logarithmic and scaled values must be finite.

Use `expr_bin::counts::write_expr_counts` with the original integer data
when summing cells into pseudobulk counts. In particular, converting a
rounded float to `u64` cannot recover the count before rounding.

Version 3 uses the same magic, 128-byte header, checksums, section ordering,
alignment and optional name tables as version 2. Its header specifies format
version 3 and the raw count transform. Its value section is row-major
little-endian `u64` with exactly eight bytes per value.
`expr_bin::counts::mmap_expr_counts` reads this version. The floating-point
reader and older releases reject it as an unsupported version.

The opt-in row ID extension for versions 2 and 3 sets flag bit 8 and stores
an offset and byte count as two little-endian u64 fields at 112 and 120.
The final 64-byte-aligned string table has one unique nonblank ID per row.
Without the flag those fields remain zero. Readers without extension support
reject this flag. Display names may repeat.
