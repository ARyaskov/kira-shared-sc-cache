//! Generated reader and writer cases that run against the current source.

use std::{fs, path::Path};

mod common;
use common::TempPath;
use kira_shared_sc_cache::expr_bin::counts::{
    ExprCountsWriteInput, mmap_expr_counts, write_expr_counts,
};
use kira_shared_sc_cache::{
    ExprBinWriteInput, ExprCacheMode, ExprTransform, Layer, LayerInput, LayerValues, MatrixState,
    Provenance, SharedCacheOpenOptions, SharedCacheWriteInput, SourceFile, crc64_ecma,
    mmap_expr_bin, mmap_shared_cache, mmap_shared_cache_with, write_expr_bin_with_metadata,
    write_shared_cache,
};

fn mutated(original: &[u8], offset: usize) -> Vec<u8> {
    let mut bytes = original.to_vec();
    bytes[offset] ^= 1;
    bytes
}

fn reject_mutations(path: &Path, original: &[u8], header: usize, opens: impl Fn(&Path) -> bool) {
    for offset in [0, 8, header - 1, header, original.len() - 1] {
        fs::write(path, mutated(original, offset)).unwrap();
        assert!(!opens(path), "accepted a mutation at byte {offset}");
    }
    fs::write(path, &original[..original.len() - 1]).unwrap();
    assert!(!opens(path), "accepted a truncated file");
}

#[test]
fn generated_csc_keeps_counts_and_labelled_axes() {
    let directory = TempPath::dir("kira_mutation", "csc");
    let path = directory.join("counts.bin");
    let copy = directory.join("copy.bin");
    for genes in 0..5_usize {
        for cells in 0..4_usize {
            let labels = vec!["duplicate symbol".to_owned(); genes];
            let ids = (0..genes)
                .map(|g| format!("ENSG{g:04}"))
                .collect::<Vec<_>>();
            let types = (0..genes)
                .map(|g| {
                    if g % 2 == 0 {
                        "Gene Expression"
                    } else {
                        "Antibody Capture"
                    }
                    .to_owned()
                })
                .collect::<Vec<_>>();
            let barcodes = (0..cells).map(|c| format!("{c:04}")).collect::<Vec<_>>();
            let count = |g, c| ((g * 11 + c * 7) % 5) as u32;
            let mut pointers = vec![0];
            let mut rows = Vec::new();
            let mut values = Vec::new();
            for c in 0..cells {
                for g in 0..genes {
                    let value = count(g, c);
                    if value != 0 {
                        rows.push(g as u32);
                        values.push(value);
                    }
                }
                pointers.push(values.len() as u64);
            }
            let corrected: Vec<_> = values.iter().map(|&v| v as f32 * 0.5).collect();
            let layers = [
                Layer {
                    name: "spliced",
                    values: LayerInput::U32(&values),
                },
                Layer {
                    name: "ambient_corrected",
                    values: LayerInput::F32(&corrected),
                },
            ];
            let provenance = Provenance {
                matrix_state: MatrixState::Filtered,
                sources: vec![SourceFile {
                    name: "counts.mtx".into(),
                    bytes: 0,
                    crc64: 0,
                }],
                ..Default::default()
            };
            let input = SharedCacheWriteInput {
                genes: &labels,
                barcodes: &barcodes,
                col_ptr: &pointers,
                row_idx: &rows,
                values_u32: &values,
                feature_ids: Some(&ids),
                feature_types: Some(&types),
                provenance: Some(&provenance),
                layers: &layers,
            };
            write_shared_cache(&path, &input).unwrap();
            write_shared_cache(&copy, &input).unwrap();
            let original = fs::read(&path).unwrap();
            assert_eq!(original, fs::read(&copy).unwrap());
            for options in [
                SharedCacheOpenOptions::STRICT,
                SharedCacheOpenOptions::TRUSTED,
            ] {
                let view = mmap_shared_cache_with(&path, &options).unwrap();
                assert_eq!((view.n_genes(), view.n_cells()), (genes, cells));
                assert_eq!(view.genes().to_vec(), labels);
                assert_eq!(view.feature_ids().unwrap().to_vec(), ids);
                assert_eq!(view.feature_types().unwrap().to_vec(), types);
                assert_eq!(view.barcodes().to_vec(), barcodes);
                assert_eq!(view.provenance(), Some(&provenance));
                assert_eq!(
                    view.layer("ambient_corrected"),
                    Some(LayerValues::F32(&corrected))
                );
                assert_eq!(view.layer("spliced"), Some(LayerValues::U32(&values)));
                for c in 0..cells {
                    let start = view.col_ptr()[c] as usize;
                    let end = view.col_ptr()[c + 1] as usize;
                    let mut dense = vec![0; genes];
                    for (&g, &value) in view.row_idx()[start..end]
                        .iter()
                        .zip(&view.values_u32()[start..end])
                    {
                        dense[g as usize] = value;
                    }
                    assert_eq!(dense, (0..genes).map(|g| count(g, c)).collect::<Vec<_>>());
                }
            }
            if genes == 4 && cells == 3 {
                reject_mutations(&path, &original, 256, |p| mmap_shared_cache(p).is_ok());
                let offset = u64::from_le_bytes(original[88..96].try_into().unwrap()) as usize;
                fs::write(&path, mutated(&original, offset)).unwrap();
                assert!(mmap_shared_cache(&path).is_err());
                assert!(mmap_shared_cache_with(&path, &SharedCacheOpenOptions::TRUSTED).is_ok());
                let mut layout = original.clone();
                layout[88..96].copy_from_slice(&((offset + 64) as u64).to_le_bytes());
                layout[120..128].fill(0);
                let checksum = crc64_ecma(&layout[..256]);
                layout[120..128].copy_from_slice(&checksum.to_le_bytes());
                fs::write(&path, layout).unwrap();
                assert!(mmap_shared_cache_with(&path, &SharedCacheOpenOptions::TRUSTED).is_err());

                fs::write(&path, &original).unwrap();
                let duplicate = vec![ids[0].clone(); genes];
                let invalid = SharedCacheWriteInput {
                    feature_ids: Some(&duplicate),
                    ..input
                };
                assert!(write_shared_cache(&path, &invalid).is_err());
                assert_eq!(fs::read(&path).unwrap(), original);
            }
        }
    }
}

#[test]
fn dense_expression_versions_preserve_values() {
    let path = TempPath::file("kira_mutation", "expr");
    for genes in 1..=3_usize {
        for samples in 1..=4_usize {
            let values: Vec<_> = (0..genes * samples).map(|i| i as f32 * 0.25).collect();
            let counts: Vec<_> = (0..genes * samples).map(|i| (1 << 24) + i as u64).collect();

            let mut legacy = b"KIRAMTX\0".to_vec();
            for field in [1, genes as u32, samples as u32, 1] {
                legacy.extend(field.to_le_bytes());
            }
            legacy.extend(values.iter().flat_map(|v| v.to_le_bytes()));
            fs::write(&*path, &legacy).unwrap();
            let view = mmap_expr_bin(&path).unwrap();
            assert_eq!(
                (view.version(), view.genes(), view.samples()),
                (1, genes, samples)
            );
            assert_eq!(view.values(), values);
            drop(view);
            fs::write(&*path, mutated(&legacy, 8)).unwrap();
            assert!(mmap_expr_bin(&path).is_err());
            fs::write(&*path, &legacy[..legacy.len() - 1]).unwrap();
            assert!(mmap_expr_bin(&path).is_err());

            let float_input = ExprBinWriteInput {
                genes,
                samples,
                values: &values,
                mode: ExprCacheMode::Sample,
                transform: ExprTransform::ESTIMATED_COUNTS,
                ..Default::default()
            };
            write_expr_bin_with_metadata(&path, &float_input).unwrap();
            let v2 = fs::read(&*path).unwrap();
            write_expr_bin_with_metadata(&path, &float_input).unwrap();
            assert_eq!(fs::read(&*path).unwrap(), v2);
            assert_eq!(mmap_expr_bin(&path).unwrap().values(), values);
            reject_mutations(&path, &v2, 128, |p| mmap_expr_bin(p).is_ok());

            let count_input = ExprCountsWriteInput {
                genes,
                samples,
                values: &counts,
                mode: ExprCacheMode::Sample,
                ..Default::default()
            };
            write_expr_counts(&path, &count_input).unwrap();
            let v3 = fs::read(&*path).unwrap();
            write_expr_counts(&path, &count_input).unwrap();
            assert_eq!(fs::read(&*path).unwrap(), v3);
            assert_eq!(mmap_expr_counts(&path).unwrap().values(), counts);
            reject_mutations(&path, &v3, 128, |p| mmap_expr_counts(p).is_ok());
            fs::write(&*path, &v3).unwrap();
            let invalid = ExprCountsWriteInput {
                values: &[],
                ..count_input
            };
            assert!(write_expr_counts(&path, &invalid).is_err());
            assert_eq!(fs::read(&*path).unwrap(), v3);
        }
    }
}
