import csv
import sys
import tempfile
import unittest
from pathlib import Path


sys.path.insert(0, str(Path(__file__).resolve().parents[2]/"tools"))
import run_materialization_benchmark as runner
import render_materialization_benchmark as renderer


def samples():
    result = []
    for repeat, (a, b) in enumerate(((1, 2), (2, 8), (100, 100))):
        for arm, duration in (("fused", a), ("materialized-annotation", b), ("materialized-column", b)):
            row = {"dataset": "example", "strategy": "saturated", "arm": arm,
                   "family": "terrain", "size": 32, "levels": 16, "data_seed": 0,
                   "num_simplices": 10, "num_criticals": 3, "matrix_nnz": 0 if arm == "fused" else 2,
                   "repeat": str(repeat)}
            row.update({k: str(duration) for k in runner.TIMES})
            result.append(row)
    return result


class MaterializationSummaryTest(unittest.TestCase):
    def validation_fixture(self, root):
        raw = samples()
        for row in raw:
            duration = float(row["total_seconds"])
            row.update(build_seconds=.25*duration,
                       materialize_seconds=0 if row["arm"] == "fused" else .1*duration,
                       setup_seconds=.15*duration,
                       reduce_seconds=(.6 if row["arm"] == "fused" else .5)*duration,
                       tail_seconds=.75*duration,
                       barcode_matches="true", exact_pairs_match="true")
        path = Path(root)/"samples.csv"
        with path.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(raw[0]))
            writer.writeheader()
            writer.writerows(raw)
        metadata = {"datasets": [{"dataset": "example", "simplexes": 10}],
                    "repeats": 3, "strategies": ["saturated"]}
        return Path(root)/"summary.csv", runner.summarize(raw), metadata

    def test_paired_ratios_not_ratios_of_medians(self):
        rows = runner.summarize(samples())
        explicit = next(r for r in rows if r["arm"] == "materialized-annotation")
        self.assertEqual(explicit["total_over_fused_median"], 2)
        self.assertEqual(explicit["total_over_fused_q1"], 1.5)
        self.assertEqual(explicit["total_over_fused_q3"], 3)
        fused = next(r for r in rows if r["arm"] == "fused")
        self.assertNotEqual(explicit["total_over_fused_median"],
                            explicit["total_seconds_median"]/fused["total_seconds_median"])
        self.assertEqual(fused["total_over_fused_median"], 1)

    def test_nondeterministic_counts_rejected(self):
        rows = samples()
        rows[-1]["num_criticals"] = 4
        with self.assertRaises(ValueError):
            runner.summarize(rows)

    def test_renderer_keeps_case_ranges_distinct_from_quartiles(self):
        rows = runner.summarize(samples())
        groups = renderer.aggregate(rows)
        self.assertEqual(groups[0]["materialized-annotation/total_over_fused"], (2, 2, 2))
        table = renderer.render_table(groups)
        self.assertIn(r"\matrange{2.00}{2.00}{2.00}", table)
        self.assertIn("not confidence", table)
        self.assertNotIn(r"\matrange{2.00}{1.50}{3.00}", table)

    def test_compact_table_pools_only_per_input_ratios(self):
        rows = runner.summarize(samples())
        extra = [{**row, "dataset": "other", "family": "image-grid",
                  "total_over_fused_median": 4 if row["arm"] != "fused" else 1}
                 for row in rows]
        groups = renderer.aggregate(rows+extra, pool_structured=True)
        self.assertEqual(len(groups), 1)
        self.assertEqual(groups[0]["cases"], 2)
        self.assertEqual(groups[0]["materialized-annotation/total_over_fused"], (3, 2, 4))
        table = renderer.render_compact_table(groups)
        self.assertIn(r"\matrange{3.00}{2.00}{4.00}", table)
        self.assertIn("not GUDHI", table)

    def test_raw_sample_audit(self):
        with tempfile.TemporaryDirectory() as root:
            path, rows, metadata = self.validation_fixture(root)
            audit = renderer.validate_run(path, rows, metadata)
            self.assertEqual(audit["measured_samples"], 9)
            self.assertEqual(audit["case_strategy_comparisons"], 1)
            self.assertTrue(audit["paired_ratios_recomputed"])

    def test_corrupted_ratio_rejected(self):
        with tempfile.TemporaryDirectory() as root:
            path, rows, metadata = self.validation_fixture(root)
            rows[0]["total_over_fused_median"] = 99
            with self.assertRaisesRegex(ValueError, "Saved ratio"):
                renderer.validate_run(path, rows, metadata)

    def test_missing_sample_rejected(self):
        with tempfile.TemporaryDirectory() as root:
            path, rows, metadata = self.validation_fixture(root)
            sample_path = path.with_name("samples.csv")
            sample_path.write_text("\n".join(sample_path.read_text().splitlines()[:-1])+"\n")
            with self.assertRaisesRegex(ValueError, "number of measured samples"):
                renderer.validate_run(path, rows, metadata)


if __name__ == "__main__":
    unittest.main()
