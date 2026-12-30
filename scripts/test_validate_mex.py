"""Exercise the MEX validation driver and its binary comparators."""

import json
from pathlib import Path
import struct
import subprocess
import sys
import tempfile
import unittest

import numpy as np

import validate_mex

BINARY = None


class ValidationTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(prefix="kira-mex-test-")
        self.addCleanup(self.temporary.cleanup)
        self.work = Path(self.temporary.name)
        self.mex = self.work / "mex"
        self.mex.mkdir()
        (self.mex / "matrix.mtx").write_text(
            "%%MatrixMarket matrix coordinate integer general\n"
            "4 5 7\n"
            "1 1 4294967295\n2 1 2\n4 1 100\n"
            "4 2 5\n"
            "1 4 1\n2 4 17\n"
            "2 5 2\n",
            encoding="utf-8",
        )
        (self.mex / "barcodes.tsv").write_text("B-1\nB-2\nB-3\nB-4\nB-5\n", encoding="utf-8")
        self.features_file = self.mex / "features.tsv"
        self.features_file.write_text(
            "001\tDUP\tGene Expression\n"
            "002\tDUP\tGene Expression\n"
            "003\tZERO\tGene Expression\n"
            "004\tANTIBODY\tAntibody Capture\n",
            encoding="utf-8",
        )

    def test_modern_requires_feature_type(self):
        for invalid in ("001\tGENE\n", "001\tGENE\t \n", " \tGENE\tGene Expression\n"):
            with self.subTest(invalid=invalid):
                self.features_file.write_text(invalid, encoding="utf-8")
                with self.assertRaisesRegex(ValueError, "features.tsv:1"):
                    validate_mex.feature_columns(self.features_file)

    def test_legacy_two_column_table(self):
        legacy = self.mex / "genes.tsv"
        legacy.write_text("001\tSAME\n002\tSAME\n", encoding="utf-8")
        names = validate_mex.feature_columns(legacy)
        self.assertEqual(names["ids"], ["001", "002"])
        self.assertEqual(names["symbols"], ["SAME", "SAME"])
        self.assertEqual(names["types"], ["Gene Expression", "Gene Expression"])

    def test_stratification_retains_extremes(self):
        genes = np.arange(200)
        counts = genes[::-1]
        subset = validate_mex.spread(genes, counts, 64)
        self.assertEqual((subset[0], subset[-1], len(set(subset))), (199, 0, 64))

    def test_real_entry_point_and_independent_comparators(self):
        matrix, names, hashes = validate_mex.load_mex(self.mex)
        selection = validate_mex.select_expression(matrix, names)
        validate_mex.exact([0, 1, 2], selection[0], "selected RNA rows")
        validate_mex.exact([0, 1, 2, 3, 4], selection[1], "selected cells")
        for folder, provenance in [
            ("unknown", {}),
            ("raw", {"producer": "Cell Ranger", "matrix_state": "raw"}),
            ("filtered", {"matrix_state": "filtered"}),
        ]:
            with self.subTest(provenance=provenance):
                oracle = self.work / f"{folder}-oracle"
                output = self.work / f"{folder}-output"
                validate_mex.write_oracle(oracle, matrix, names, selection, provenance)
                subprocess.run([BINARY, oracle, output], check=True, capture_output=True)
                cache = output / "kira-organelle.bin"
                dense = output / "expr.bin"
                validate_mex.verify_cache(cache, matrix, names, provenance)
                result = validate_mex.verify_expression(dense, matrix, names, selection, False)
                self.assertEqual(result["selected_zero_rna_libraries"], 2)
                self.assertEqual(result["largest_selected_count"], 4294967295)
                self.assertEqual(result["nonzero_expression_values_checked"], 5)
                sidecar = validate_mex.expression_manifest(
                    dense, selection, names, hashes, provenance, validate_mex.digest(cache)
                )
                self.assertEqual(sidecar["selection"]["feature_ids"], ["001", "002", "003"])
                self.assertEqual(sidecar["selection"]["feature_symbols"], ["DUP", "DUP", "ZERO"])
                self.assertEqual(sidecar["source_sha256"], hashes)
                self.assertEqual(sidecar["expression_sha256"], validate_mex.digest(dense))
                self.assertEqual(sidecar["source_provenance"]["matrix_state"], folder)
                self.assertEqual(sidecar["normalization"]["aggregation"], "none")
                # Corrupt only the ID labels. The count values are still the same.
                bad = bytearray(dense.read_bytes())
                ids, _ = struct.unpack_from("<2Q", bad, 112)
                names_start = ids + 4 * (3 + 2)
                bad[names_start:names_start + 6] = b"002001"
                changed = self.work / "mislabelled.bin"
                changed.write_bytes(bad)
                with self.assertRaisesRegex(ValueError, "expression row IDs"):
                    validate_mex.verify_expression(changed, matrix, names, selection, False)

    def test_cli_persists_manifest(self):
        report = self.work / "report.json"
        subprocess.run([
            sys.executable, validate_mex.__file__, self.mex, "--binary", BINARY,
            "--repeats", "1", "--report", report, "--matrix-state", "raw",
        ], check=True, capture_output=True)
        manifest = json.loads((self.work / "report.json.expr.json").read_text(encoding="utf-8"))
        statistics = json.loads(report.read_text(encoding="utf-8"))
        for run in statistics["runs"]:
            phases = ("csc", "metadata", "encoding", "crc", "file_io", "file_sync",
                      "publish", "directory_sync", "cleanup")
            durations = [run[f"{phase}_ms"] for phase in phases]
            self.assertTrue(all(t >= 0 for t in durations))
            self.assertAlmostEqual(sum(durations), run["write_ms"], delta=0.00001)
        self.assertEqual(statistics["expression_sha256"], manifest["expression_sha256"])
        self.assertEqual(manifest["source_provenance"], {"producer": None, "matrix_state": "raw"})
        self.assertEqual(manifest["normalization"]["target_sum"], 10000)
        self.assertEqual(manifest["assay"], "Gene Expression")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: test_validate_mex.py <validate_mex binary>")
    BINARY = Path(sys.argv.pop()).resolve(strict=True)
    unittest.main(verbosity=2)
