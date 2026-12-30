//! Write and read representative caches from validated 10x MEX inputs.

use kira_shared_sc_cache::expr_bin::write_expr_bin_with_ids;
use kira_shared_sc_cache::{
    ExprBinWriteInput, ExprCacheMode, ExprTransform, MatrixState, Provenance,
    SharedCacheOpenOptions, SharedCacheWriteInput, layers::VelocityPolicy, mmap_expr_bin,
    mmap_shared_cache, mmap_shared_cache_with, read_shared_cache_header, write_shared_cache_timed,
};
use std::error::Error;
use std::fs;
use std::hint::black_box;
use std::path::Path;
use std::time::{Duration, Instant};

fn strings(directory: &Path, name: &str) -> Result<Vec<String>, Box<dyn Error>> {
    Ok(fs::read_to_string(directory.join(name))?
        .lines()
        .map(str::to_owned)
        .collect())
}

fn numbers<T, const WIDTH: usize>(
    directory: &Path,
    name: &str,
    decode: impl Fn([u8; WIDTH]) -> T,
) -> Result<Vec<T>, Box<dyn Error>> {
    let bytes = fs::read(directory.join(name))?;
    let (numbers, trailing) = bytes.as_chunks::<WIDTH>();
    if !trailing.is_empty() {
        return Err(format!("{name} contains a partial value").into());
    }
    Ok(numbers.iter().copied().map(decode).collect())
}

fn measure<T, E>(operation: impl FnOnce() -> Result<T, E>) -> Result<Duration, E> {
    let start = Instant::now();
    black_box(operation()?);
    Ok(start.elapsed())
}

fn manifest_value(directory: &Path, name: &str) -> Result<Option<String>, Box<dyn Error>> {
    let path = directory.join(name);
    match fs::read_to_string(path) {
        Ok(value) if !value.trim().is_empty() => Ok(Some(value.trim().to_owned())),
        Ok(_) => Ok(None),
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => Ok(None),
        Err(error) => Err(error.into()),
    }
}

fn selected_axis(
    directory: &Path,
    name: &str,
    axis_len: usize,
) -> Result<Vec<usize>, Box<dyn Error>> {
    let selected = numbers(directory, name, u32::from_le_bytes)?;
    if selected.iter().any(|&index| index as usize >= axis_len)
        || selected.windows(2).any(|p| p[0] >= p[1])
    {
        return Err(format!("{name} must contain strictly increasing in-bounds indices").into());
    }
    Ok(selected.into_iter().map(|index| index as usize).collect())
}

fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 2 {
        return Err("usage: validate_mex <oracle-directory> <output-directory>".into());
    }
    let oracle = Path::new(&args[0]);
    let output = Path::new(&args[1]);
    fs::create_dir_all(output)?;

    let genes = strings(oracle, "symbols.txt")?;
    let feature_ids = strings(oracle, "ids.txt")?;
    let feature_types = strings(oracle, "types.txt")?;
    let barcodes = strings(oracle, "barcodes.txt")?;
    let col_ptr = numbers(oracle, "pointers.u64", u64::from_le_bytes)?;
    let row_idx = numbers(oracle, "indices.u32", u32::from_le_bytes)?;
    let counts = numbers(oracle, "counts.u32", u32::from_le_bytes)?;

    let provenance = Provenance {
        producer: manifest_value(oracle, "producer.txt")?,
        matrix_state: match manifest_value(oracle, "matrix-state.txt")?.as_deref() {
            None | Some("unknown") => MatrixState::Unknown,
            Some("raw") => MatrixState::Raw,
            Some("filtered") => MatrixState::Filtered,
            Some(_) => return Err("matrix-state.txt must be unknown, raw, or filtered".into()),
        },
        ..Default::default()
    };
    let inputs = SharedCacheWriteInput {
        genes: &genes,
        barcodes: &barcodes,
        col_ptr: &col_ptr,
        row_idx: &row_idx,
        values_u32: &counts,
        feature_ids: Some(&feature_ids),
        feature_types: Some(&feature_types),
        provenance: Some(&provenance),
        ..Default::default()
    };
    let cache = output.join("kira-organelle.bin");
    let write = write_shared_cache_timed(&cache, &inputs, VelocityPolicy::ValidateTypes)?;
    // SAFETY: This benchmark requires exclusive access to its output directory.
    // All writes finish before opening views and only replace files atomically.
    let strict = measure(|| unsafe { mmap_shared_cache(&cache) })?;
    let trusted =
        measure(|| unsafe { mmap_shared_cache_with(&cache, &SharedCacheOpenOptions::TRUSTED) })?;
    let header = measure(|| read_shared_cache_header(&cache))?;
    let view = unsafe { mmap_shared_cache(&cache) }?;
    assert_eq!(view.col_ptr(), col_ptr);
    assert_eq!(view.row_idx(), row_idx);
    assert_eq!(view.values_u32(), counts);
    assert!(view.genes().iter().eq(genes.iter().map(String::as_str)));
    assert!(
        view.barcodes()
            .iter()
            .eq(barcodes.iter().map(String::as_str))
    );
    assert!(
        view.feature_ids()
            .expect("stable feature IDs")
            .iter()
            .eq(feature_ids.iter().map(String::as_str))
    );
    assert!(
        view.feature_types()
            .expect("feature types")
            .iter()
            .eq(feature_types.iter().map(String::as_str))
    );

    let rna = view.modality_stats("Gene Expression")?;
    for (name, data) in [
        (
            "rna.u64",
            rna.libsize
                .iter()
                .flat_map(|v| v.to_le_bytes())
                .collect::<Vec<_>>(),
        ),
        (
            "detected.u32",
            rna.detected.iter().flat_map(|v| v.to_le_bytes()).collect(),
        ),
    ] {
        fs::write(output.join(name), data)?;
    }
    // The validation driver selects strata. The denominator still covers all RNA rows.
    let gene_rows = selected_axis(oracle, "selected-rows.u32", genes.len())?;
    let cell_columns = selected_axis(oracle, "selected-cells.u32", barcodes.len())?;
    if gene_rows
        .iter()
        .any(|&row| feature_types[row] != "Gene Expression")
    {
        return Err("selected-rows.u32 must contain only Gene Expression rows".into());
    }
    let selected_names: Vec<_> = gene_rows.iter().map(|&row| genes[row].clone()).collect();
    let selected_ids: Vec<_> = gene_rows
        .iter()
        .map(|&row| feature_ids[row].clone())
        .collect();
    let selected_cells: Vec<_> = cell_columns
        .iter()
        .map(|&cell| barcodes[cell].clone())
        .collect();
    let samples = cell_columns.len();
    let mut expression = vec![0.0; gene_rows.len() * samples];
    for (output_column, &cell) in cell_columns.iter().enumerate() {
        let start = usize::try_from(col_ptr[cell])?;
        let end = usize::try_from(col_ptr[cell + 1])?;
        let total = rna.libsize[cell];
        if total == 0 {
            continue;
        }
        for (output_row, &input_row) in gene_rows.iter().enumerate() {
            if let Ok(index) = row_idx[start..end].binary_search(&(input_row as u32)) {
                let normalized = f64::from(counts[start + index]) * 1e4 / total as f64;
                expression[output_row * samples + output_column] = normalized.ln_1p() as f32;
            }
        }
    }
    let expr = output.join("expr.bin");
    write_expr_bin_with_ids(
        &expr,
        &ExprBinWriteInput {
            genes: gene_rows.len(),
            samples,
            values: &expression,
            mode: ExprCacheMode::Cell,
            transform: ExprTransform::LOG1P_CP10K,
            gene_names: Some(&selected_names),
            sample_names: Some(&selected_cells),
        },
        Some(&selected_ids),
    )?;
    // SAFETY: The generated expression file is private to this run.
    let dense = unsafe { mmap_expr_bin(&expr) }?;
    dense.validate_normalized_columns()?;
    assert_eq!(dense.values(), expression);
    assert!(
        dense
            .gene_names()
            .expect("symbols")
            .iter()
            .eq(selected_names.iter().map(String::as_str))
    );
    assert!(
        dense
            .feature_ids()
            .expect("IDs")
            .iter()
            .eq(selected_ids.iter().map(String::as_str))
    );
    assert!(
        dense
            .sample_names()
            .expect("barcodes")
            .iter()
            .eq(selected_cells.iter().map(String::as_str))
    );
    let times = [
        ("write", write.total()),
        ("csc", write.csc),
        ("metadata", write.metadata),
        ("encoding", write.encoding),
        ("crc", write.crc),
        ("file_io", write.file_io),
        ("file_sync", write.file_sync),
        ("publish", write.publish),
        ("directory_sync", write.directory_sync),
        ("cleanup", write.cleanup),
        ("strict", strict),
        ("trusted", trusted),
        ("header", header),
    ];
    let fields = times.map(|(name, time)| format!("\"{name}_ms\":{:.6}", time.as_secs_f64() * 1e3));
    println!("{{{}}}", fields.join(","));
    Ok(())
}
