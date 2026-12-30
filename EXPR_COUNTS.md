# Dense expression counts

The floating-point representation of `expr.bin` v1 is available through
`write_expr_bin_with_metadata` and `mmap_expr_bin`. Observed raw counts in this
layout must be nonnegative integers through 2^24. Count estimates may be
fractional and use the `EstimatedCounts` descriptor (kind 5). Size-factor
normalized values and count estimates must be finite and nonnegative.
Logarithmic and scaled values must be finite.

Use `expr_bin::counts::write_expr_counts` with the original integer data
when summing cells into pseudobulk counts. In particular, converting a
rounded float to `u64` cannot recover the count before rounding.

The integer representation uses the same version 1 header and sets flag bit
9 for little-endian `u64` values. Its transform must describe observed raw
counts. Each value uses exactly eight bytes in row-major order.
`expr_bin::counts::mmap_expr_counts` reads this representation. Both readers
check the value type even when the matrix is empty or the open mode is trusted.

Optional stable row IDs set flag bit 8 and store an offset and byte count as
two little-endian u64 fields at 112 and 120. The final 64-byte-aligned string
table has one unique nonblank ID per row. Without the flag those fields
remain zero. Display names may repeat.

For log-normalized nonnegative input and a positive pseudocount p, the
minimum is log(p) in the specified base. A zero pseudocount has no finite
lower bound. A positive scale factor declares normalization to a fixed
column sum S, so the maximum is log(S + p). Use a zero scale for a variable
size factor without that guarantee. Bounds allow one float32 rounding step,
except that log1p of counts must never be negative.

Linear size-factor normalized values with a positive target S may not
exceed S, allowing one float32 step. These per-value bounds are applied
on writes and strict reads. Use
`ExprBinMmap::validate_normalized_columns` to check the fixed target at the
column level. This opt-in scan uses conservative rounding bounds in
linear units and permits totals below the target for partial feature
panels or empty libraries. It reports that no fixed target is available
for variable size factors. If the denominator was computed from a feature
subset that excludes some of the stored rows, use an unspecified target
because the sum across all stored rows can exceed that target.
