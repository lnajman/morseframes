import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
import run_matching_ablation as ablation


class MatchingAblationToolTest(unittest.TestCase):
    def rows(self):
        rows = []
        for repeat, factor in enumerate([1, 2, 3]):
            for strategy, multiplier in [("all-critical", 2), ("saturated", 1),
                                         ("gudhi", 4), ("standard", 8)]:
                row = {name: "1" for name in (
                    "num_simplices", "num_criticals", "working_set", "initial_labels",
                    "max_annotation", "face_scans", "xor_input", "xor_updates", "intervals")}
                row.update({name: str(factor * multiplier) for name in (
                    "build_seconds", "setup_seconds", "reduce_seconds", "total_seconds")})
                rows.append({"dataset": "toy", "strategy": strategy,
                             "repeat": str(repeat), **row})
        return rows

    def test_paired_ratios_and_interpolated_quartiles(self):
        rows = {row["strategy"]: row for row in ablation.summarize(self.rows())}
        self.assertEqual(rows["saturated"]["repeats"], 3)
        self.assertEqual(rows["saturated"]["total_seconds_median"], 2)
        self.assertEqual(rows["saturated"]["total_seconds_q1"], 1.5)
        self.assertEqual(rows["saturated"]["gudhi_over_method_median"], 4)
        self.assertEqual(rows["saturated"]["all_critical_over_method_median"], 2)
        self.assertEqual(rows["saturated"]["standard_over_method_median"], 8)

    def test_structural_metrics_must_be_deterministic(self):
        rows = self.rows()
        rows[0]["xor_input"] = "10"
        with self.assertRaisesRegex(ValueError, "Nondeterministic structural metric"):
            ablation.summarize(rows)

    def test_structured_suite_has_one_shared_flat_control_per_size(self):
        cases = ablation.make_cases(
            ["flat-grid", "terrain", "image-grid"], [32, 64, 128], [4, 16], [0, 1, 2])
        self.assertEqual(len(cases), 39)
        self.assertEqual(len({case.dataset for case in cases}), 39)
        self.assertEqual(sum(case.family == "flat-grid" for case in cases), 3)
        self.assertTrue(all(case.levels == 1 and case.data_seed == 0
                            for case in cases if case.family == "flat-grid"))

    def test_structured_case_generation_is_reproducible_and_closed(self):
        for family, levels in (("flat-grid", 1), ("terrain", 4), ("image-grid", 16)):
            case = ablation.Case("toy", family, 3, levels, 0)
            complex_ = ablation.build_case(case, Path("unused"))
            repeated = ablation.build_case(case, Path("unused"))
            self.assertEqual(len(complex_), 33)
            self.assertLessEqual(complex_.num_levels, levels)
            self.assertEqual(
                [(complex_.vertices(s), complex_.filtration(s)) for s in complex_.filtration_order],
                [(repeated.vertices(s), repeated.filtration(s)) for s in repeated.filtration_order])
            for simplex in complex_.filtration_order:
                for face in complex_.boundary(simplex):
                    self.assertLessEqual(complex_.filtration(face), complex_.filtration(simplex))
            if family == "flat-grid":
                self.assertEqual(complex_.num_levels, 1)

    def test_invalid_or_duplicate_cases_are_rejected(self):
        for families, sizes, levels in ((["terrain"], [1], [4]),
                                        (["terrain"], [4], [1]),
                                        (["image-grid"], [4, 4], [4]),
                                        (["unknown"], [4], [4])):
            with self.assertRaises(ValueError):
                ablation.make_cases(families, sizes, levels, [0])

    def test_summary_retains_case_factors(self):
        rows = self.rows()
        for row in rows:
            row.update(family="terrain", size="32", levels="4", data_seed="2", actual_levels="4")
        result = ablation.summarize(rows)
        self.assertTrue(all(row["family"] == "terrain" and row["size"] == "32"
                            and row["data_seed"] == "2" for row in result))


if __name__ == "__main__":
    unittest.main()
