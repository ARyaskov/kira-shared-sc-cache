//! Scientific layer validation and exact CSC projection tests.

mod common;

use common::TempPath;
use kira_shared_sc_cache::layers::{CscLayer, LayerError, VelocityPolicy, validate_layer_profile};
use kira_shared_sc_cache::{
    Layer, LayerInput, LayerValues, SharedCacheMmap, SharedCacheWriteInput, mmap_shared_cache,
    write_shared_cache,
};

fn open_matrix(layers: &[Layer<'_>]) -> (TempPath, SharedCacheMmap) {
    let path = TempPath::file("kira_layers", "csc");
    write_shared_cache(
        path.as_ref(),
        &SharedCacheWriteInput {
            genes: &["id001".into(), "id002".into(), "id003".into()],
            barcodes: &["cell01".into(), "cell02".into()],
            col_ptr: &[0, 2, 4],
            row_idx: &[0, 2, 1, 2],
            values_u32: &[1, 5, 7, 9],
            layers,
            ..Default::default()
        },
    )
    .unwrap();
    let mapping = mmap_shared_cache(path.as_ref()).unwrap();
    (path, mapping)
}

#[test]
fn matching_velocity_partition_and_corrected_values_pass() {
    let (_path, matrix) = open_matrix(&[
        Layer {
            name: "spliced",
            values: LayerInput::U32(&[0, 3, 1, 4]),
        },
        Layer {
            name: "unspliced",
            values: LayerInput::U32(&[1, 2, 4, 4]),
        },
        Layer {
            name: "ambiguous",
            values: LayerInput::U32(&[0, 0, 2, 1]),
        },
        Layer {
            name: "ambient_corrected",
            values: LayerInput::F32(&[0.25, 2.75, 5.0, 8.5]),
        },
        Layer {
            name: "scaled",
            values: LayerInput::F32(&[-1.0, 0.0, 1.0, 2.0]),
        },
    ]);
    validate_layer_profile(&matrix, VelocityPolicy::RequireRawCountPartition).unwrap();
    assert_eq!(
        matrix.layer("ambient_corrected"),
        Some(LayerValues::F32(&[0.25, 2.75, 5.0, 8.5]))
    );
}

#[test]
fn profile_checks_reserved_types_and_ambient_range() {
    for (name, values, expected) in [
        ("spliced", LayerInput::F32(&[0.0, 3.0, 2.0, 1.0]), "u32"),
        ("ambient_corrected", LayerInput::U32(&[0, 3, 2, 1]), "f32"),
    ] {
        let (_path, matrix) = open_matrix(&[Layer { name, values }]);
        assert_eq!(
            validate_layer_profile(&matrix, VelocityPolicy::ValidateTypes),
            Err(LayerError::Dtype {
                name: name.into(),
                expected
            })
        );
    }
    let (_path, matrix) = open_matrix(&[Layer {
        name: "ambient_corrected",
        values: LayerInput::F32(&[0.0, 0.5, -0.125, 2.375]),
    }]);
    assert_eq!(
        validate_layer_profile(&matrix, VelocityPolicy::ValidateTypes),
        Err(LayerError::InvalidValue {
            name: "ambient_corrected".into(),
            position: 2,
        })
    );
}

#[test]
fn partition_check_is_explicit_and_uses_wide_arithmetic() {
    let (_path, matrix) = open_matrix(&[Layer {
        name: "spliced",
        values: LayerInput::U32(&[0, 0, 0, 0]),
    }]);
    validate_layer_profile(&matrix, VelocityPolicy::ValidateTypes).unwrap();
    assert_eq!(
        validate_layer_profile(&matrix, VelocityPolicy::RequireRawCountPartition),
        Err(LayerError::MissingVelocityLayer("unspliced"))
    );

    let (_path, matrix) = open_matrix(&[
        Layer {
            name: "spliced",
            values: LayerInput::U32(&[u32::MAX, 3, 1, 4]),
        },
        Layer {
            name: "unspliced",
            values: LayerInput::U32(&[2, 2, 4, 4]),
        },
        Layer {
            name: "ambiguous",
            values: LayerInput::U32(&[0, 0, 2, 1]),
        },
    ]);
    validate_layer_profile(&matrix, VelocityPolicy::ValidateTypes).unwrap();
    assert_eq!(
        validate_layer_profile(&matrix, VelocityPolicy::RequireRawCountPartition),
        Err(LayerError::VelocityMismatch {
            position: 0,
            expected: 1,
            actual: 4_294_967_297
        })
    );
}

#[test]
fn independent_layer_aligns_by_feature_and_cell_and_survives_serialization() {
    let (_path, matrix) = open_matrix(&[]);
    let layer = CscLayer::new(
        "ambient_corrected",
        (3, 2),
        &[0, 2, 3],
        &[1, 2, 1],
        LayerInput::F32(&[0.0, 4.5, 6.75]),
    )
    .unwrap();
    let aligned = layer.align_to(&matrix).unwrap();
    let (_path, archived) = open_matrix(&[aligned.as_layer()]);
    assert_eq!(
        archived.layer("ambient_corrected"),
        Some(LayerValues::F32(&[0.0, 4.5, 6.75, 0.0]))
    );
    assert_eq!(archived.values_u32(), &[1, 5, 7, 9]);
}

#[test]
fn independent_support_is_preserved_when_projection_is_lossy() {
    let (_path, matrix) = open_matrix(&[]);
    let layer = CscLayer::new(
        "unspliced",
        (3, 2),
        &[0, 0, 2],
        &[0, 1],
        LayerInput::U32(&[3, 6]),
    )
    .unwrap();
    assert_eq!(
        layer.align_to(&matrix).unwrap_err(),
        LayerError::OutsideSupport {
            name: "unspliced".into(),
            row: 0,
            column: 1,
        }
    );
    assert_eq!(layer.shape(), (3, 2));
    assert_eq!(layer.col_ptr(), &[0, 0, 2]);
    assert_eq!(layer.row_idx(), &[0, 1]);
    assert!(matches!(layer.values(), LayerInput::U32(&[3, 6])));
}

#[test]
fn independent_layer_rejects_bad_csc_and_values() {
    assert!(matches!(
        CscLayer::new("counts", (3, 2), &[0, 1, 0], &[], LayerInput::U32(&[])),
        Err(LayerError::InvalidCsc(_))
    ));
    assert!(matches!(
        CscLayer::new(
            "counts",
            (3, 2),
            &[0, 2, 2],
            &[1, 1],
            LayerInput::U32(&[1, 2])
        ),
        Err(LayerError::InvalidCsc(_))
    ));
    assert!(matches!(
        CscLayer::new("counts", (3, 2), &[0, 1, 1], &[3], LayerInput::U32(&[1])),
        Err(LayerError::InvalidCsc(_))
    ));
    assert!(matches!(
        CscLayer::new(
            "ambient_corrected",
            (3, 2),
            &[0, 1, 1],
            &[0],
            LayerInput::F32(&[f32::INFINITY])
        ),
        Err(LayerError::InvalidValue { position: 0, .. })
    ));
    let (_path, matrix) = open_matrix(&[]);
    let empty = CscLayer::new("counts", (3, 1), &[0, 0], &[], LayerInput::U32(&[])).unwrap();
    assert!(matches!(
        empty.align_to(&matrix),
        Err(LayerError::ShapeMismatch { .. })
    ));
}
