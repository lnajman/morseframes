import builtins
import csv
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools"))
import render_matching_ablation as renderer  # noqa: E402


def fixture_rows():
    rows = []
    for index, dataset in enumerate(("random50-16d", "random100-4d", "senate104")):
        for strategy in renderer.METHODS:
            row = {"dataset": dataset, "strategy": strategy, "repeats": 3,
                   "num_simplices": (index + 1) * 100, "num_criticals": 50,
                   "working_set": 75, "initial_labels": 150, "max_annotation": 4,
                   "face_scans": 200, "xor_input": 30, "xor_updates": 10, "intervals": 5}
            for metric in renderer.TIMES:
                row.update({metric + "_median": 0.01, metric + "_q1": 0.008, metric + "_q3": 0.02})
            for metric in renderer.RATIOS:
                value = (1, 3, 9)[index]
                row.update({metric + "_median": value, metric + "_q1": value * 0.8,
                            metric + "_q3": value * 1.2})
            rows.append(row)
    return rows


def write_csv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


class MatchingAblationRendererTest(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.input = self.root / "summary.csv"
        self.raw = fixture_rows()
        write_csv(self.input, self.raw)
        self.rows = renderer.read_summary(self.input)

    def test_portfolio_uses_range_of_paired_ratio_medians(self):
        summary = renderer.summarize_portfolio(self.rows)[0]
        self.assertEqual(summary.gudhi_ratio, renderer.Statistic(3, 1, 9))
        self.assertAlmostEqual(summary.critical_percent, (50 + 25 + 100 / 6) / 3)
        self.assertAlmostEqual(summary.xor_per_simplex, (0.3 + 0.15 + 0.1) / 3)
        self.assertAlmostEqual(summary.time_us, 10000)
        table = renderer.render_portfolio(self.rows)
        self.assertIn(r"\ratiorange{3.00}{1.00}{9.00}", table)
        self.assertNotIn(r"\ratioiqr{3.00}", table)

    def test_selected_uses_provided_paired_ratios_and_original_strategies(self):
        table = renderer.render_selected(self.rows)
        self.assertIn(r"\ratioiqr{3.00}{2.40}{3.60}", table)
        self.assertEqual(table.count(r"\texttt{random50-16d}"), 4)
        self.assertNotIn(r"\texttt{all-critical}", table)
        self.assertIn(r"\label{tab:paper-roadmap-selected}", table)

    def test_structural_means_are_case_normalized(self):
        table = renderer.render_structural(self.rows)
        self.assertIn(r"30.6\% & 45.8\% & 0.92 & 1.22 & 0.183", table)
        self.assertIn(r"\label{tab:paper-structural-roadmap}", table)

    def test_ablation_fallback_does_not_claim_median_of_sum(self):
        table = renderer.render_ablation(self.rows)
        self.assertIn(r"\label{tab:matching-ablation}", table)
        self.assertIn("sums the separate setup and compute medians", table)
        self.assertIn(r"\ratioiqr{10.00}{8.00}{20.00}", table)
        self.assertEqual(table.count(r"\texttt{all-critical}"), 3)

    def test_reducer_uses_median_of_repeat_sums(self):
        samples = []
        for row in self.rows:
            for repeat, (setup, reduce) in enumerate(((1, 9), (2, 1), (9, 2))):
                samples.append({"dataset": row.dataset, "strategy": row.strategy, "repeat": repeat,
                                "setup_seconds": setup, "reduce_seconds": reduce})
        path = self.root / "samples.csv"
        write_csv(path, samples)
        reducers = renderer.reducer_medians(path, self.rows)
        self.assertEqual(reducers["senate104", "f-max"], 10)
        self.assertIn("median of repeat-wise setup plus compute", renderer.render_ablation(self.rows, reducers))
        write_csv(path, samples[:-1])
        with self.assertRaisesRegex(ValueError, "Sample counts"):
            renderer.reducer_medians(path, self.rows)

    def test_rejects_incomplete_duplicate_or_invalid_summary(self):
        for rows, message in ((self.raw[:-1], "Incomplete"), (self.raw + self.raw[:1], "Duplicate"),
                              ([{**self.raw[0], "total_seconds_median": "nan"}] + self.raw[1:], "finite"),
                              ([{**self.raw[0], "gudhi_over_method_q1": 100}] + self.raw[1:], "Unordered")):
            with self.subTest(message=message):
                write_csv(self.input, rows)
                with self.assertRaisesRegex(ValueError, message):
                    renderer.read_summary(self.input)

    def test_no_figure_cli_never_imports_matplotlib(self):
        original_import = builtins.__import__

        def guarded_import(name, *args, **kwargs):
            if name.startswith("matplotlib"):
                raise AssertionError("matplotlib must be optional for table generation")
            return original_import(name, *args, **kwargs)

        output = self.root / "tables"
        with patch("builtins.__import__", side_effect=guarded_import):
            self.assertEqual(renderer.main(["--input", str(self.input), "--output-dir", str(output), "--no-figure"]), 0)
        self.assertEqual({path.name for path in output.iterdir()},
                         {"selected_table.tex", "portfolio_table.tex", "structural_table.tex", "ablation_table.tex"})
        for path in output.iterdir():
            text = path.read_text()
            self.assertIn(r"\begin{table*}", text)
            self.assertIn(r"\end{table*}", text)
            self.assertIn(r"\providecommand{\ratioiqr}", text)
            self.assertIn(r"\providecommand{\ratiorange}", text)


if __name__ == "__main__":
    unittest.main()
