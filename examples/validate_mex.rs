//! Write and read representative caches from validated 10x MEX inputs.

use kira_shared_sc_cache::{
    ExprBinWriteInput, ExprCacheMode, ExprTransform, MatrixState, Provenance,
    SharedCacheOpenOptions, SharedCacheWriteInput, mmap_expr_bin, mmap_shared_cache,
    mmap_shared_cache_with, read_shared_cache_header, write_expr_bin_with_metadata,
    write_shared_cache,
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
        producer: Some("10x Genomics Cell Ranger".into()),
        matrix_state: MatrixState::Filtered,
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
    let write = measure(|| write_shared_cache(&cache, &inputs))?;
    let strict = measure(|| mmap_shared_cache(&cache))?;
    let trusted = measure(|| mmap_shared_cache_with(&cache, &SharedCacheOpenOptions::TRUSTED))?;
    let header = measure(|| read_shared_cache_header(&cache))?;
    let view = mmap_shared_cache(&cache)?;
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
    // Select expressed RNA rows and cell columns in their original order.
    // The normalization denominator includes all RNA features of the cell.
    let gene_rows: Vec<_> = feature_types
        .iter()
        .zip(view.gene_totals().expect("gene totals"))
        .enumerate()
        .filter_map(|(row, (kind, total))| {
            (kind == "Gene Expression" && *total != 0).then_some(row)
        })
        .take(64)
        .collect();
    let samples = barcodes.len().min(127);
    let selected_names: Vec<_> = gene_rows
        .iter()
        .map(|&row| feature_ids[row].clone())
        .collect();
    let mut expression = vec![0.0; gene_rows.len() * samples];
    for cell in 0..samples {
        let start = usize::try_from(col_ptr[cell])?;
        let end = usize::try_from(col_ptr[cell + 1])?;
        let total = rna.libsize[cell];
        if total == 0 {
            continue;
        }
        for (output_row, &input_row) in gene_rows.iter().enumerate() {
            if let Ok(index) = row_idx[start..end].binary_search(&(input_row as u32)) {
                let normalized = f64::from(counts[start + index]) * 1e4 / total as f64;
                expression[output_row * samples + cell] = normalized.ln_1p() as f32;
            }
        }
    }
    let expr = output.join("expr.bin");
    write_expr_bin_with_metadata(
        &expr,
        &ExprBinWriteInput {
            genes: gene_rows.len(),
            samples,
            values: &expression,
            mode: ExprCacheMode::Cell,
            transform: ExprTransform::LOG1P_CP10K,
            gene_names: Some(&selected_names),
            sample_names: Some(&barcodes[..samples]),
        },
    )?;
    assert_eq!(mmap_expr_bin(&expr)?.values(), expression);
    println!(
        "{{\"write_ms\":{:.6},\"strict_ms\":{:.6},\"trusted_ms\":{:.6},\"header_ms\":{:.6}}}",
        write.as_secs_f64() * 1e3,
        strict.as_secs_f64() * 1e3,
        trusted.as_secs_f64() * 1e3,
        header.as_secs_f64() * 1e3
    );
    Ok(())
}
