"""Check a 10x count cache and time repeated writes and opens."""

import argparse
import gzip
import hashlib
from importlib.metadata import version as package_version
import json
from pathlib import Path
import platform
import re
import statistics
import struct
import subprocess
import tempfile

import anndata as ad
import numpy as np
import pandas as pd
import scipy
from scipy import io, sparse


def source_file(directory, *candidates):
    for stem in candidates:
        for suffix in ("", ".gz"):
            path = directory / (stem + suffix)
            if path.is_file():
                return path
    raise ValueError(f"missing one of {candidates} in {directory}")


def read_text(path):
    if path.suffix == ".gz":
        with gzip.open(path, mode="rt", encoding="utf-8") as src:
            return src.read().splitlines()
    return path.read_text(encoding="utf-8").splitlines()


def exact(expected, actual, label):
    try:
        np.testing.assert_array_equal(actual, expected)
    except AssertionError as error:
        raise ValueError(f"{label} differs") from error


def qualify_comparator():
    exact([7, 11, 13], [7, 11, 13], "counts")
    for expected, wrong, label in (
        (["AAAA-1", "CCCC-1"], ["CCCC-1", "AAAA-1"], "barcodes"),
        ([7, 11, 13], [7, 12, 13], "counts"),
    ):
        try:
            exact(expected, wrong, label)
        except ValueError as error:
            if str(error) == f"{label} differs":
                continue
            raise
        raise AssertionError(f"comparison accepted the changed {label}")


def digest(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def feature_columns(path):
    rows = [line.split("\t") for line in read_text(path)]
    legacy = path.name.removesuffix(".gz") == "genes.tsv"
    min_columns = 2 if legacy else 3
    for line, row in enumerate(rows, 1):
        if len(row) < min_columns or (legacy and len(row) != min_columns):
            raise ValueError(f"{path.name}:{line} must have "
                             + ("two columns" if legacy else "an ID, name and feature type"))
        if not row[0].strip() or not row[1].strip() or (not legacy and not row[2].strip()):
            raise ValueError(f"{path.name}:{line} contains a blank feature field")
    return {
        "ids": [row[0] for row in rows],
        "symbols": [row[1] for row in rows],
        "types": ["Gene Expression" if legacy else row[2] for row in rows],
    }


def load_mex(directory):
    matrix_file = source_file(directory, "matrix.mtx")
    features_file = source_file(directory, "features.tsv", "genes.tsv")
    barcodes_file = source_file(directory, "barcodes.tsv")
    coordinates = io.mmread(matrix_file, spmatrix=True)
    if (not sparse.issparse(coordinates) or coordinates.dtype.kind not in "fui"
            or not np.isfinite(coordinates.data).all()
            or np.any(coordinates.data < 1)
            or np.any(coordinates.data != np.floor(coordinates.data))
            or np.any(coordinates.data > np.iinfo(np.uint32).max)):
        raise ValueError("expected sparse, strictly positive uint32 input counts")
    matrix = coordinates.astype(np.int64).tocsc()
    matrix.sort_indices()
    if matrix.nnz != coordinates.nnz:
        raise ValueError("source contains duplicate coordinates")
    names = feature_columns(features_file)
    names["barcodes"] = read_text(barcodes_file)
    if matrix.shape != (len(names["ids"]), len(names["barcodes"])):
        raise ValueError("matrix dimensions differ from the MEX axis tables")
    for axis in ("ids", "barcodes"):
        if any(not key.strip() for key in names[axis]) or len(set(names[axis])) != len(names[axis]):
            raise ValueError(f"{axis} must contain nonempty unique keys")
    return matrix, names, {
        path.name: digest(path)
        for path in (matrix_file, features_file, barcodes_file)
    }


def spread(indices, scores, limit):
    """Select equally spaced ranks, retaining both extremes."""
    ordered = indices[np.argsort(scores[indices], kind="stable")]
    if len(ordered) <= limit:
        return ordered
    if limit <= 1:
        return ordered[-limit:] if limit else ordered[:0]
    positions = np.arange(limit, dtype=np.int64) * (len(ordered) - 1) // (limit - 1)
    return ordered[positions]


def select_expression(matrix, names):
    rna_indices = np.flatnonzero(np.asarray(names["types"]) == "Gene Expression")
    if not len(rna_indices):
        raise ValueError("validation requires at least one Gene Expression row")
    if matrix.shape[1] == 0:
        raise ValueError("validation requires at least one cell")
    rna = matrix[rna_indices]
    row_counts = np.asarray(matrix.sum(axis=1)).ravel()
    column_counts = np.asarray(rna.sum(axis=0)).ravel()

    # Include frequently observed features as well as low and high positive count ranks.
    positive_rows = rna_indices[row_counts[rna_indices] > 0]
    detected = matrix.getnnz(axis=1)
    frequent = np.argsort(-detected[positive_rows], kind="stable")[:16]
    anchors = positive_rows[frequent]
    zero_rows = rna_indices[row_counts[rna_indices] == 0][:1]
    remaining = np.setdiff1d(positive_rows, anchors, assume_unique=True)
    rows = np.sort(np.concatenate((
        anchors,
        zero_rows,
        spread(remaining, row_counts, 64 - len(anchors) - len(zero_rows)),
    )))

    # A zero RNA library can still contain ADT counts. Exercise both cases when present.
    total_counts = np.asarray(matrix.sum(axis=0)).ravel()
    zero_cells = np.concatenate((
        np.flatnonzero((column_counts == 0) & (total_counts == 0))[:1],
        np.flatnonzero((column_counts == 0) & (total_counts > 0))[:1],
    ))
    positive_cells = np.flatnonzero(column_counts > 0)
    mixed = positive_cells[column_counts[positive_cells] != total_counts[positive_cells]]
    rna_fraction = column_counts / np.maximum(total_counts, 1)
    mixed_anchors = mixed[np.argsort(rna_fraction[mixed], kind="stable")[:8]]
    remaining = np.setdiff1d(positive_cells, mixed_anchors, assume_unique=True)
    cells = np.sort(np.concatenate((
        mixed_anchors,
        zero_cells,
        spread(remaining, column_counts, 127 - len(mixed_anchors) - len(zero_cells)),
    )))
    return rows, cells


def write_oracle(directory, matrix, names, selection, provenance):
    directory.mkdir()
    for name, values in names.items():
        (directory / f"{name}.txt").write_text("\n".join(values) + "\n", encoding="utf-8")
    for name, value in provenance.items():
        (directory / f"{name.replace('_', '-')}.txt").write_text(value, encoding="utf-8")
    rows, cells = selection
    for name, array, dtype in (
        ("selected-rows.u32", rows, "<u4"),
        ("selected-cells.u32", cells, "<u4"),
        ("pointers.u64", matrix.indptr, "<u8"),
        ("indices.u32", matrix.indices, "<u4"),
        ("counts.u32", matrix.data, "<u4"),
    ):
        np.asarray(array, dtype=dtype).tofile(directory / name)


def strings(data, offset, length):
    section = memoryview(data)[offset:offset + length]
    count = struct.unpack_from("<I", section)[0]
    offsets = np.frombuffer(section, "<u4", count + 1, offset=4)
    blob = section[4 + (count + 1) * 4:]
    return [bytes(blob[low:high]).decode("utf-8") for low, high in zip(offsets[:-1], offsets[1:])]


def verify_cache(path, matrix, names, expected_provenance):
    data = path.read_bytes()
    magic, major, minor = struct.unpack_from("<4sHH", data)
    if magic != b"KORG" or (major, minor) != (1, 0):
        raise ValueError("expected KORG v1")
    genes, cells, nnz, gs, gl, bs, bl, ps, rs, vs, n_blocks, table, size = (
        struct.unpack_from("<13Q", data, 16)
    )
    exact((*matrix.shape, matrix.nnz, len(data)), (genes, cells, nnz, size), "KORG header")
    exact(names["symbols"], strings(data, gs, gl), "KORG gene names")
    exact(names["barcodes"], strings(data, bs, bl), "KORG barcodes")
    pointers = np.frombuffer(data, "<u8", cells + 1, offset=ps)
    indices = np.frombuffer(data, "<u4", nnz, offset=rs)
    counts = np.frombuffer(data, "<u4", nnz, offset=vs)
    exact(matrix.indptr, pointers, "KORG CSC pointers")
    exact(matrix.indices, indices, "KORG CSC indices")
    exact(matrix.data, counts, "KORG counts")

    blocks = {}
    for i in range(n_blocks):
        kind, _, start, length = struct.unpack_from("<IIQQ", data, table + 64 * i)
        if kind <= 6:
            blocks[kind] = start, length
    exact(names["ids"], strings(data, *blocks[1]), "KORG feature IDs")
    exact(names["types"], strings(data, *blocks[2]), "KORG feature types")
    provenance = strings(data, *blocks[3])
    metadata = dict(zip(provenance[::2], provenance[1::2], strict=True))
    # An omitted field is the on-disk representation of unknown provenance.
    if metadata != expected_provenance:
        raise ValueError(f"KORG provenance differs: {metadata!r} != {expected_provenance!r}")
    for kind, oracle, dtype, label in (
        (4, np.asarray(matrix.sum(axis=0)).ravel(), "<u8", "library sizes"),
        (5, np.asarray(matrix.sum(axis=1)).ravel(), "<u8", "gene totals"),
        (6, matrix.getnnz(axis=1), "<u4", "gene detection counts"),
    ):
        offset, length = blocks[kind]
        actual = np.frombuffer(memoryview(data)[offset:offset + length], dtype)
        exact(oracle, actual, label)

    return sparse.csr_matrix(
        (counts, indices.astype(np.int32), pointers.astype(np.int64)), shape=(cells, genes)
    )


def verify_h5ad(path, counts, matrix, names):
    obs = pd.DataFrame(index=names["barcodes"])
    var = pd.DataFrame({"symbol": names["symbols"], "feature_type": names["types"]},
                       index=names["ids"])
    ad.AnnData(counts, obs=obs, var=var).write_h5ad(path)
    reopened = ad.read_h5ad(path)
    oracle = matrix.T.tocsr()
    exact(oracle.shape, reopened.X.shape, "H5AD axes")
    exact(names["barcodes"], reopened.obs_names.tolist(), "H5AD observations")
    exact(names["ids"], reopened.var_names.tolist(), "H5AD variable IDs")
    exact(names["symbols"], reopened.var["symbol"].tolist(), "H5AD display symbols")
    exact(names["types"], reopened.var["feature_type"].tolist(), "H5AD feature types")
    exact(oracle.indptr, reopened.X.indptr, "H5AD row pointers")
    exact(oracle.indices, reopened.X.indices, "H5AD indices")
    exact(oracle.data, reopened.X.data, "H5AD counts")


def verify_expression(path, matrix, names, selection, with_scanpy):
    data = path.read_bytes()
    if data[:8] != b"KIRAMTX\x00":
        raise ValueError("expected KIRAMTX expression cache")
    version, genes, samples, flags, transform, base, scale, pseudocount = struct.unpack_from(
        "<6I2f", data, 8
    )
    exact((1, 3 | (1 << 8), 3, 1, 10000, 1),
          (version, flags, transform, base, scale, pseudocount), "expression metadata")
    start, length, gs, gl, bs, bl = struct.unpack_from("<6Q", data, 40)
    fs, fl = struct.unpack_from("<2Q", data, 112)
    values = np.frombuffer(memoryview(data)[start:start + length], "<f4").reshape(genes, samples)
    rna = np.asarray(names["types"]) == "Gene Expression"
    total = np.asarray(matrix[rna].sum(axis=0)).ravel()
    all_modalities = np.asarray(matrix.sum(axis=0)).ravel()
    rows, cells = selection
    exact((len(rows), len(cells)), (genes, samples), "expression shape")
    exact(np.asarray(names["symbols"])[rows], strings(data, gs, gl), "expression row symbols")
    exact(np.asarray(names["ids"])[rows], strings(data, fs, fl), "expression row IDs")
    exact(np.asarray(names["barcodes"])[cells], strings(data, bs, bl), "expression cell IDs")
    raw = matrix[rows][:, cells].toarray().astype(np.float64)
    ratio = np.divide(10000 * raw, total[cells], out=np.zeros_like(raw),
                      where=total[cells] > 0)
    expected = np.log1p(ratio).astype(np.float32)
    np.testing.assert_allclose(values, expected, rtol=1e-6, atol=1e-7)
    scanpy_result = {}
    if with_scanpy:
        import scanpy as sc

        reference = ad.AnnData(matrix[rna][:, cells].T.tocsr().astype(np.float64))
        sc.pp.normalize_total(reference, target_sum=1e4)
        sc.pp.log1p(reference)
        rna_rows = np.searchsorted(np.flatnonzero(rna), rows)
        scanpy_values = reference.X[:, rna_rows].T.toarray().astype(np.float32)
        np.testing.assert_allclose(values, scanpy_values, rtol=1e-6, atol=1e-7)
        scanpy_result = {
            "scanpy": package_version("scanpy"),
            "scanpy_max_absolute_error": float(np.max(np.abs(values - scanpy_values))),
        }
    return {
        **scanpy_result,
        "expression_values_checked": int(expected.size),
        "nonzero_expression_values_checked": int(np.count_nonzero(expected)),
        "max_absolute_error": float(np.max(np.abs(values - expected))),
        "cells_with_non_rna_counts": int(np.count_nonzero(total != all_modalities)),
        "selected_zero_rna_libraries": int(np.count_nonzero(total[cells] == 0)),
        "largest_selected_count": int(raw.max()),
        "rna_umis": int(total.sum()),
    }


def expression_manifest(path, selection, names, source_sha256, provenance, cache_sha256):
    rows, cells = selection
    return {
        "schema_version": 1,
        "expression_sha256": digest(path),
        "source_cache_sha256": cache_sha256,
        "source_sha256": source_sha256,
        "source_provenance": {
            "producer": provenance.get("producer"),
            "matrix_state": provenance.get("matrix_state", "unknown"),
        },
        "assay": "Gene Expression",
        "normalization": {
            "transform": "log1p",
            "target_sum": 10000,
            "denominator": "sum of counts across all RNA features in each cell",
            "zero_library": "emit zeros",
            "aggregation": "none",
            "order": ["select assay", "normalize per cell", "apply log1p", "subset axes"],
        },
        "selection": {
            "feature_ids": [names["ids"][row] for row in rows],
            "feature_symbols": [names["symbols"][row] for row in rows],
            "cell_ids": [names["barcodes"][cell] for cell in cells],
        },
    }


def benchmark(binary, oracle, output, repeats):
    apple = platform.system() == "Darwin"
    time = ["/usr/bin/time", "-l"] if apple else ["/usr/bin/time", "-f", "rss_kib=%M"]
    rss_pattern = r"([0-9]+)\s+maximum resident set size" if apple else r"rss_kib=([0-9]+)"
    runs = []
    for _ in range(repeats):
        run = subprocess.run([*time, binary, oracle, output],
                             check=True, capture_output=True, text=True)
        result = json.loads(run.stdout)
        match = re.search(rss_pattern, run.stderr)
        if match is None:
            raise ValueError("could not parse process peak RSS")
        rss_bytes = int(match[1]) * (1 if apple else 1024)
        result["peak_process_rss_mib"] = rss_bytes / 1024**2
        runs.append(result)
    return {name: statistics.median(row[name] for row in runs) for name in runs[0]}, runs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mex", type=Path, help="directory holding the 10x MEX matrix")
    parser.add_argument("--binary", required=True, type=Path, help="release validate_mex example")
    parser.add_argument("--baseline", type=Path, help="alternate with a baseline example binary")
    parser.add_argument("--repeats", type=int, default=7)
    parser.add_argument("--scanpy", action="store_true", help="also compare with Scanpy CP10K")
    parser.add_argument("--report", required=True, type=Path)
    parser.add_argument("--producer", help="explicit source tool name")
    parser.add_argument("--matrix-state", choices=("unknown", "raw", "filtered"), default="unknown")
    parser.add_argument("--manifest", type=Path, help="expression sidecar path (default: REPORT.expr.json)")
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("--repeats must be positive")
    manifest = args.manifest or args.report.with_name(f"{args.report.name}.expr.json")
    if manifest.resolve() == args.report.resolve():
        parser.error("--report and --manifest must name different files")
    provenance = {}
    if args.producer is not None:
        producer = args.producer.strip()
        if not producer or any(c in producer for c in ("\n", "\r", "\x00")):
            parser.error("--producer must be a nonblank single-line name")
        provenance["producer"] = producer
    if args.matrix_state != "unknown":
        provenance["matrix_state"] = args.matrix_state
    qualify_comparator()
    matrix, names, digests = load_mex(args.mex)
    selection = select_expression(matrix, names)
    with tempfile.TemporaryDirectory(prefix="kira-validate-mex-") as directory:
        work = Path(directory)
        oracle, output = work / "oracle", work / "output"
        write_oracle(oracle, matrix, names, selection, provenance)
        if args.baseline:
            # Alternate the order to reduce systematic drift in the filesystem cache.
            binaries = [(args.baseline.resolve(), work / "original"), (args.binary.resolve(), output)]
            paired = {folder: [] for _, folder in binaries}
            for i in range(args.repeats):
                for binary, folder in binaries[::1 if i % 2 == 0 else -1]:
                    paired[folder].extend(benchmark(binary, oracle, folder, 1)[1])
            for name in ("kira-organelle.bin", "expr.bin", "rna.u64", "detected.u32"):
                exact(digest(work / "original" / name), digest(output / name), name)
            runs = paired[output]
            medians = {k: statistics.median(r[k] for r in runs) for k in runs[0]}
        else:
            medians, runs = benchmark(args.binary.resolve(), oracle, output, args.repeats)
        rna = matrix[np.asarray(names["types"]) == "Gene Expression"]
        exact(np.asarray(rna.sum(axis=0)).ravel(), np.fromfile(output / "rna.u64", "<u8"),
              "RNA library sizes")
        exact(rna.getnnz(axis=0), np.fromfile(output / "detected.u32", "<u4"),
              "detected RNA features")
        cache = output / "kira-organelle.bin"
        counts = verify_cache(cache, matrix, names, provenance)
        verify_h5ad(output / "counts.h5ad", counts, matrix, names)
        expr = output / "expr.bin"
        expression = verify_expression(expr, matrix, names, selection, args.scanpy)
        cache_sha256 = digest(cache)
        sidecar = expression_manifest(expr, selection, names, digests, provenance, cache_sha256)
        result = {
            "source_sha256": digests,
            "features": matrix.shape[0],
            "cells": matrix.shape[1],
            "nnz": matrix.nnz,
            "total_umis": int(matrix.sum()),
            "feature_types": sorted(set(names["types"])),
            "cache_bytes": cache.stat().st_size,
            "cache_sha256": cache_sha256,
            "expression_sha256": sidecar["expression_sha256"],
            "scipy": scipy.__version__,
            "anndata": package_version("anndata"),
            "numpy": np.__version__,
            "medians": medians,
            "runs": runs,
            **expression,
        }
        if args.baseline:
            baseline = paired[work / "original"]
            result["baseline_runs"] = baseline
            result["baseline_medians"] = {
                k: statistics.median(r[k] for r in baseline) for k in baseline[0]
            }
        manifest.write_text(json.dumps(sidecar, indent=2) + "\n", encoding="utf-8")
        args.report.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
