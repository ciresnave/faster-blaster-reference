import csv
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
import sys

sys.path.insert(0, str(ROOT))

from analyze_test_strength import assess_test_file, aggregate_operations, render_tsv, write_text
from reconcile_operation_surfaces import DEFAULT_JUDGE, extract_judge_canonical


class AnalyzeTestStrengthRegressionTests(unittest.TestCase):
    TARGET_OPERATIONS = ("sormqr", "dormqr", "sorghr", "dorghr")
    TARGET_FILES = {
        "sormqr": ROOT / "tests" / "lapack_computational" / "test_sormqr_basic.c",
        "dormqr": ROOT / "tests" / "lapack_computational" / "test_dormqr_basic.c",
        "sorghr": ROOT / "tests" / "lapack_computational" / "test_sorghr_basic.c",
        "dorghr": ROOT / "tests" / "lapack_computational" / "test_dorghr_basic.c",
    }

    def read_rows(self, out_dir: Path) -> dict[str, dict[str, str]]:
        with (out_dir / "operations.tsv").open("r", encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            return {row["operation"]: row for row in reader}

    def test_template_driven_dedicated_tests_promote_in_operations_tsv(self) -> None:
        _, canonical_ops = extract_judge_canonical(DEFAULT_JUDGE)
        known_names = set(canonical_ops)
        canonical_names = set(canonical_ops)
        assessments = [
            assess_test_file(path.resolve(), known_names, canonical_names)
            for path in self.TARGET_FILES.values()
        ]
        rows = [aggregate.to_row() for aggregate in aggregate_operations(list(self.TARGET_OPERATIONS), assessments)]

        with tempfile.TemporaryDirectory() as tmp_dir:
            out_dir = Path(tmp_dir)
            write_text(out_dir / "operations.tsv", render_tsv(rows))
            rows = self.read_rows(out_dir)

            for operation, min_asserts in {
                "sormqr": 13.0,
                "dormqr": 13.0,
                "sorghr": 9.0,
                "dorghr": 9.0,
            }.items():
                with self.subTest(operation=operation):
                    row = rows[operation]
                    self.assertEqual(row["strength"], "edge-rich")
                    self.assertEqual(row["numeric_validation"], "True")
                    self.assertGreaterEqual(float(row["dedicated_weighted_test_cases"]), 6.0)
                    self.assertGreaterEqual(float(row["dedicated_weighted_asserts"]), min_asserts)

                    edge_categories = set(filter(None, row["edge_categories"].split(",")))
                    self.assertTrue(
                        {"boundary", "failure", "invalid", "numeric"}.issubset(edge_categories)
                    )


if __name__ == "__main__":
    unittest.main()