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


if __name__ == "__main__":
    unittest.main()
