import builtins
import csv
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools"))
import render_structured_ablation as renderer  # noqa: E402


def fixture_rows():
    rows = []
    for family in renderer.FAMILIES:
        for size in (32, 64, 128):
            for levels in ((1,) if family == "flat-grid" else (4, 16)):
                for seed in ((0,) if family == "flat-grid" else (0, 1, 2)):
                    for strategy in renderer.METHODS:
                        count = 100 * 2 ** seed
                        row = {
                            "dataset": f"{family}-{size}-{levels}-{seed}", "strategy": strategy,
                            "family": family, "size": size, "levels": levels, "data_seed": seed,
                            "actual_levels": levels, "repeats": 15, "num_simplices": count,
                            "num_criticals": count if strategy == "all-critical" else 50,
                            "working_set": 75, "initial_labels": 150, "max_annotation": 4,
                            "face_scans": 200, "xor_input": 30, "xor_updates": 10, "intervals": 5,
                        }
                        for metric in renderer.TIMES:
                            value = {"build_seconds": (0.001, 0.009, 0.003)[seed],
                                     "setup_seconds": 0.002, "reduce_seconds": 0.002,
                                     "total_seconds": (0.010, 0.020, 0.040)[seed]}[metric]
                            row.update({metric + "_median": value, metric + "_q1": value * 0.7,
                                        metric + "_q3": value * 1.4})
                        for metric in renderer.RATIOS:
                            value = (1, 3, 9)[seed]
                            row.update({metric + "_median": value, metric + "_q1": value * 0.8,
                                        metric + "_q3": value * 1.2})
                        rows.append(row)
    return rows


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def fixture_samples(rows):
    samples = []
    for row in rows:
        for repeat in range(row.repeats):
            setup, reduce = ((1, 9), (2, 1), (9, 2))[repeat % 3]
            factor = row.data_seed + 1
            samples.append({
                "dataset": row.dataset, "strategy": row.strategy, "repeat": repeat,
                "family": row.family, "size": row.size, "levels": row.levels,
                "data_seed": row.data_seed, "actual_levels": row.actual_levels,
                "setup_seconds": factor * setup, "reduce_seconds": factor * reduce,
                "barcode_matches": "true",
            })
    return samples


class StructuredAblationRendererTest(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.input = self.root / "summary.csv"
        self.raw = fixture_rows()
        write_csv(self.input, self.raw)
        self.rows = renderer.read_summary(self.input)

    def test_full_grid_has_39_cases_and_15_conditions(self):
        self.assertEqual(len(self.rows), 39 * 7)
        self.assertEqual(len({row.dataset for row in self.rows}), 39)
        self.assertEqual(len(renderer.conditions(self.rows)), 15)
        self.assertEqual({row.repeats for row in self.rows}, {15})
        self.assertEqual(self.rows[0].actual_levels, 4)
        conditions = renderer.conditions(self.rows)
        self.assertEqual(conditions[:2], [("terrain", 32, 4), ("terrain", 32, 16)])
        self.assertEqual(conditions[-1], ("flat-grid", 128, 1))

    def test_aggregates_supplied_paired_ratio_medians_not_iqr_or_time_ratios(self):
        condition = ("terrain", 128, 4)
        result = renderer.summarize_ratios(self.rows, condition, "f-max", "all_critical_over_method")
        self.assertEqual(result, renderer.Statistic(3, 1, 9))
        # All-critical and matched median times are equal in this fixture.
        self.assertNotEqual(result.median, 1)
        table = renderer.render_conditions(self.rows)
        self.assertIn(r"\structuredrange{3.00}{1.00}{9.00}", table)
        self.assertNotIn(r"\structuredrange{3.00}{2.40}{3.60}", table)
        self.assertIn("terrain & 128 & 4 & 3 & 20.000", table)
        self.assertIn("not within-case quartiles or confidence intervals", table)

    def test_flat_ratios_are_single_points_and_methods_are_fixed(self):
        table = renderer.render_conditions(self.rows)
        data = [line for line in table.splitlines() if " & " in line][1:]
        self.assertEqual(len(data), 15)
        flat = [line for line in data if line.startswith("flat-grid &")]
        self.assertEqual(len(flat), 3)
        for line in flat:
            self.assertNotIn(r"\structuredrange", line)
            self.assertIn(" & 1 & 1 & 10.000 & 1.00 & 1.00 & 1.00 & 1.00", line)
        self.assertEqual(table.count(r"\structuredrange{3.00}{1.00}{9.00}"), 12 * 4)
        self.assertIn("Same-level & Saturated & $f$-max & $f$-min", table)
        self.assertIn("no best-method selection", table)

    def test_costs_are_25_fixed_method_rows_only_at_side128(self):
        table = renderer.render_costs(self.rows)
        data = [line for line in table.splitlines() if r"\texttt{" in line]
        self.assertEqual(len(data), 25)
        for method in ("all-critical", *renderer.MATCHED):
            self.assertEqual(table.count(renderer._method(method)), 5)
        self.assertNotIn(r"\texttt{standard}", table)
        self.assertNotIn(r"\texttt{gudhi}", table)
        self.assertIn("terrain (4) & " + renderer._method("f-max")
                      + " & 25.0 & 37.5 & 0.750 & 0.150 & 3.000 & -- & 20.000", table)
        self.assertIn(r"$S_\partial/|K|$", table)
        self.assertIn("GUDHI/method", table)
        self.assertIn("sibling samples.csv is absent", table)
        self.assertNotIn(r"\mathbb", table)

    def test_nonzero_tiny_critical_percent_remains_visible(self):
        for row in self.raw:
            row["num_simplices"] = 97283
            row["num_criticals"] = 97283 if row["strategy"] == "all-critical" else 1
            row["working_set"] = 1
            row["xor_input"] = 1
        write_csv(self.input, self.raw)
        table = renderer.render_costs(renderer.read_summary(self.input))
        self.assertIn(r"\texttt{f-max} & 0.00103 &", table)
        self.assertIn(" & 0.00103 & 0.00103 & 0.00154 & 1.03e-05 & ", table)
        self.assertNotIn(r"\texttt{f-max} & 0.0 &", table)
        self.assertIn("three significant digits", table)

    def test_reducer_is_median_of_repeat_sums_then_median_across_seeds(self):
        samples = fixture_samples(self.rows)
        self.assertEqual(len(samples), 4095)
        path = self.root / "samples.csv"
        write_csv(path, samples)
        reducers = renderer.reducer_medians(path, self.rows)
        self.assertEqual(reducers["terrain-128-4-0", "f-max"], 10)
        self.assertEqual(reducers["terrain-128-4-1", "f-max"], 20)
        table = renderer.render_costs(self.rows, reducers)
        self.assertIn(" & 3.000 & 20000.000 & 20.000 & ", table)
        self.assertIn("repeat-wise setup plus compute", table)
        self.assertIn("not a sum of separate stage medians", table)
        self.assertIn("Stage medians need not sum", table)
        self.assertNotIn("unavailable", table)

    def test_rejects_malformed_summary(self):
        mutations = (
            ("family", "unknown", "metadata"), ("size", 63, "metadata"),
            ("levels", 1, "metadata"), ("data_seed", 3, "metadata"),
            ("actual_levels", 5, "metadata"), ("actual_levels", "", "numeric"),
            ("strategy", "plateau-greedy", "strategy"), ("repeats", 0, "Empty"),
            ("repeats", 2, "repeat count"), ("num_simplices", 0, "Empty"),
            ("num_criticals", 101, "Too many"), ("working_set", 2.5, "integer"),
            ("total_seconds_median", "nan", "finite"), ("build_seconds_median", -1, "nonnegative"),
            ("gudhi_over_method_q1", 100, "Unordered"),
            ("gudhi_over_method_q1", 0, "positive"),
        )
        for key, value, message in mutations:
            with self.subTest(key=key, value=value):
                rows = [dict(row) for row in self.raw]
                rows[0][key] = value
                write_csv(self.input, rows)
                with self.assertRaisesRegex(ValueError, message):
                    renderer.read_summary(self.input)

    def test_rejects_missing_methods_seeds_duplicates_and_inconsistent_cases(self):
        variants = [
            (self.raw[:-1], "Incomplete summary"),
            (self.raw + self.raw[:1], "Duplicate summary"),
            ([row for row in self.raw if row["dataset"] != "terrain-32-4-2"], "Incomplete data seeds"),
        ]
        for key, value, message in (("actual_levels", 3, "Inconsistent metadata"),
                                    ("num_simplices", 101, "Inconsistent simplex")):
            rows = [dict(row) for row in self.raw]
            rows[0][key] = value
            variants.append((rows, message))
        rows = [dict(row) for row in self.raw]
        for row in rows:
            if row["dataset"] == "terrain-32-4-1":
                row["data_seed"] = 0
        variants.append((rows, "Duplicate structured case"))
        for rows, message in variants:
            with self.subTest(message=message):
                write_csv(self.input, rows)
                with self.assertRaisesRegex(ValueError, message):
                    renderer.read_summary(self.input)

    def test_flat_requires_level1_seed0(self):
        for key, value in (("levels", 4), ("data_seed", 1), ("actual_levels", 2)):
            with self.subTest(key=key):
                rows = [dict(row) for row in self.raw]
                next(row for row in rows if row["family"] == "flat-grid")[key] = value
                write_csv(self.input, rows)
                with self.assertRaisesRegex(ValueError, "metadata"):
                    renderer.read_summary(self.input)

    def test_rejects_empty_summary(self):
        self.input.write_text("dataset,strategy\n", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "empty"):
            renderer.read_summary(self.input)

    def test_rejects_invalid_samples_instead_of_silent_fallback(self):
        path = self.root / "samples.csv"
        self.assertIsNone(renderer.reducer_medians(path, self.rows))
        samples = fixture_samples(self.rows)
        variants = [(samples[:-1], "Sample counts"),
                    (samples + samples[:1], "duplicate sample")]
        for key, value, message in (
            ("dataset", "unknown", "Unknown"), ("repeat", 15, "Invalid sample repeat"),
            ("repeat", -1, "nonnegative"), ("repeat", 0.5, "integer"),
            ("actual_levels", 3, "Inconsistent sample metadata"),
            ("barcode_matches", "false", "Barcode mismatch"),
            ("setup_seconds", "nan", "finite"), ("reduce_seconds", -1, "nonnegative"),
        ):
            changed = [dict(row) for row in samples]
            changed[0][key] = value
            variants.append((changed, message))
        for rows, message in variants:
            with self.subTest(message=message):
                write_csv(path, rows)
                with self.assertRaisesRegex(ValueError, message):
                    renderer.reducer_medians(path, self.rows)

    def test_cli_emits_only_two_booktabs_tables_without_plotting(self):
        original_import = builtins.__import__

        def guarded_import(name, *args, **kwargs):
            if name.startswith(("matplotlib", "numpy")):
                raise AssertionError("Table rendering must not require plotting libraries")
            return original_import(name, *args, **kwargs)

        for with_samples in (False, True):
            with self.subTest(with_samples=with_samples):
                if with_samples:
                    write_csv(self.root / "samples.csv", fixture_samples(self.rows))
                output = self.root / str(with_samples)
                with patch("builtins.__import__", side_effect=guarded_import):
                    self.assertEqual(renderer.main(["--input", str(self.input),
                                                    "--output-dir", str(output)]), 0)
                self.assertEqual({path.name for path in output.iterdir()},
                                 {"condition_table.tex", "cost_table.tex"})
                for name, label in (("condition_table.tex", "tab:structured-matching"),
                                    ("cost_table.tex", "tab:structured-costs")):
                    text = (output / name).read_text()
                    self.assertIn(r"\begin{table*}", text)
                    self.assertIn(r"\end{table*}", text)
                    self.assertIn(r"\label{" + label + "}", text)
                    self.assertIn("non-dedicated, shared machine", text)
                    self.assertIn(r"\toprule", text)
                    self.assertIn(r"\renewcommand{\arraystretch}{1.3}", text)

    def test_cli_invalid_input_does_not_write_partial_tables(self):
        write_csv(self.input, self.raw[:-1])
        output = self.root / "invalid"
        with patch("sys.stderr"), self.assertRaises(SystemExit) as caught:
            renderer.main(["--input", str(self.input), "--output-dir", str(output)])
        self.assertEqual(caught.exception.code, 2)
        self.assertFalse(output.exists())


if __name__ == "__main__":
    unittest.main()
