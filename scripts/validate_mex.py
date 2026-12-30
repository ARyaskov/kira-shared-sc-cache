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
    features = [line.split("\t") for line in read_text(features_file)]
    if not all(len(row) >= 2 for row in features):
        raise ValueError("feature rows must contain an ID and a display name")
    names = {
        "ids": [row[0] for row in features],
        "symbols": [row[1] for row in features],
        "types": [row[2] if len(row) >= 3 else "Gene Expression" for row in features],
        "barcodes": read_text(barcodes_file),
    }
    if matrix.shape != (len(names["ids"]), len(names["barcodes"])):
        raise ValueError("matrix dimensions differ from the MEX axis tables")
    for axis in ("ids", "barcodes"):
        if not all(names[axis]) or len(set(names[axis])) != len(names[axis]):
            raise ValueError(f"{axis} must contain nonempty unique keys")
    return matrix, names, {
        path.name: digest(path)
        for path in (matrix_file, features_file, barcodes_file)
    }


def write_oracle(directory, matrix, names):
    directory.mkdir()
    for name, values in names.items():
        (directory / f"{name}.txt").write_text("\n".join(values) + "\n", encoding="utf-8")
    for name, array, dtype in (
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


def verify_cache(path, matrix, names):
    data = path.read_bytes()
    magic, major, minor = struct.unpack_from("<4sHH", data)
    if magic != b"KORG" or (major, minor) != (1, 2):
        raise ValueError("expected KORG 1.2")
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
    if metadata.get("matrix_state") != "filtered":
        raise ValueError("expected filtered matrix provenance")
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


def verify_expression(path, matrix, names, with_scanpy):
    data = path.read_bytes()
    if data[:8] != b"KIRAMTX\x00":
        raise ValueError("expected KIRAMTX expression cache")
    version, genes, cells, mode, transform, base, scale, pseudocount = struct.unpack_from(
        "<6I2f", data, 8
    )
    exact((2, 3, 3, 1, 10000, 1), (version, mode, transform, base, scale, pseudocount),
          "expression metadata")
    start, length, gs, gl, bs, bl = struct.unpack_from("<6Q", data, 40)
    values = np.frombuffer(memoryview(data)[start:start + length], "<f4").reshape(genes, cells)
    rna = np.asarray(names["types"]) == "Gene Expression"
    total = np.asarray(matrix[rna].sum(axis=0)).ravel()
    all_modalities = np.asarray(matrix.sum(axis=0)).ravel()
    rows = np.flatnonzero(rna & (matrix.getnnz(axis=1) != 0))[:64]
    exact((len(rows), min(matrix.shape[1], 127)), (genes, cells), "expression shape")
    exact(np.asarray(names["ids"])[rows], strings(data, gs, gl), "expression row IDs")
    exact(names["barcodes"][:cells], strings(data, bs, bl), "expression cell IDs")
    raw = matrix[rows, :cells].toarray().astype(np.float64)
    ratio = np.divide(10000 * raw, total[:cells], out=np.zeros_like(raw),
                      where=total[:cells] > 0)
    expected = np.log1p(ratio).astype(np.float32)
    np.testing.assert_allclose(values, expected, rtol=1e-6, atol=1e-7)
    scanpy_result = {}
    if with_scanpy:
        import scanpy as sc

        reference = ad.AnnData(matrix[rna, :cells].T.tocsr().astype(np.float64))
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
        "max_absolute_error": float(np.max(np.abs(values - expected))),
        "cells_with_non_rna_counts": int(np.count_nonzero(total != all_modalities)),
        "rna_umis": int(total.sum()),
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
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("--repeats must be positive")
    qualify_comparator()
    matrix, names, digests = load_mex(args.mex)
    with tempfile.TemporaryDirectory(prefix="kira-validate-mex-") as directory:
        work = Path(directory)
        oracle, output = work / "oracle", work / "output"
        write_oracle(oracle, matrix, names)
        if args.baseline:
            # Alternate the order to reduce systematic drift in the filesystem cache.
            binaries = [(args.baseline.resolve(), work / "original"), (args.binary.resolve(), output)]
            paired = {folder: [] for _, folder in binaries}
            for i in range(args.repeats):
                for binary, folder in binaries[::1 if i % 2 == 0 else -1]:
                    paired[folder].extend(benchmark(binary, oracle, folder, 1)[1])
            for name in ("kira-organelle.bin", "expr.bin"):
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
        counts = verify_cache(cache, matrix, names)
        verify_h5ad(output / "counts.h5ad", counts, matrix, names)
        expression = verify_expression(output / "expr.bin", matrix, names, args.scanpy)
        result = {
            "source_sha256": digests,
            "features": matrix.shape[0],
            "cells": matrix.shape[1],
            "nnz": matrix.nnz,
            "total_umis": int(matrix.sum()),
            "feature_types": sorted(set(names["types"])),
            "cache_bytes": cache.stat().st_size,
            "cache_sha256": digest(cache),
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
        args.report.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
