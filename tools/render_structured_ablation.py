#!/usr/bin/env python3
"""Render structured-grid ablation tables without running any benchmarks.

Summary columns follow run_matching_ablation.py, with family, size, levels,
data_seed, and actual_levels added. A sibling samples.csv supplies repeat-wise
setup + reduce medians; without it the reducer column is explicitly unavailable.
Rendering needs only the Python standard library. LaTeX fragments use booktabs.
"""

from __future__ import annotations

import argparse
import csv
import math
import statistics
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable


MATCHED = ("same-level-reduction", "saturated", "f-max", "f-min")
METHODS = ("all-critical", *MATCHED, "gudhi", "standard")
FAMILIES = ("terrain", "image-grid", "flat-grid")
COUNTS = ("num_simplices", "num_criticals", "working_set", "initial_labels",
          "max_annotation", "face_scans", "xor_input", "xor_updates", "intervals")
TIMES = ("build_seconds", "setup_seconds", "reduce_seconds", "total_seconds")
RATIOS = ("all_critical_over_method", "gudhi_over_method", "standard_over_method")
Condition = tuple[str, int, int]
CaseKey = tuple[str, str]


@dataclass(frozen=True)
class Statistic:
    median: float
    low: float
    high: float


@dataclass(frozen=True)
class SummaryRow:
    dataset: str
    strategy: str
    family: str
    size: int
    levels: int
    data_seed: int
    actual_levels: int
    repeats: int
    counts: dict[str, int]
    metrics: dict[str, Statistic]

    @property
    def condition(self) -> Condition:
        return self.family, self.size, self.levels


def _number(raw: dict[str, str], key: str) -> float:
    try:
        value = float(raw[key])
    except (KeyError, TypeError, ValueError) as exc:
        raise ValueError(f"Missing or invalid numeric column {key!r}.") from exc
    if not math.isfinite(value) or value < 0:
        raise ValueError(f"Column {key!r} must be finite and nonnegative.")
    return value


def _integer(raw: dict[str, str], key: str) -> int:
    value = _number(raw, key)
    if not value.is_integer():
        raise ValueError(f"Column {key!r} must be an integer.")
    return int(value)


def _metadata(raw: dict[str, str]) -> tuple[str, int, int, int, int]:
    family = raw.get("family", "")
    size, levels, seed, actual = (_integer(raw, key) for key in
                                  ("size", "levels", "data_seed", "actual_levels"))
    if (family not in FAMILIES or size not in (32, 64, 128)
            or levels not in ((1,) if family == "flat-grid" else (4, 16))
            or seed not in ((0,) if family == "flat-grid" else (0, 1, 2))
            or not 1 <= actual <= levels):
        raise ValueError(f"Invalid structured metadata: {family}/{size}/{levels}/{seed}/{actual}.")
    return family, size, levels, seed, actual


def read_summary(path: Path) -> list[SummaryRow]:
    rows = []
    seen = set()
    metadata = {}
    cases = {}
    with path.open(newline="", encoding="utf-8") as stream:
        for raw in csv.DictReader(stream):
            dataset, strategy = raw.get("dataset", ""), raw.get("strategy", "")
            if not dataset or strategy not in METHODS:
                raise ValueError(f"Invalid dataset/strategy: {dataset!r}/{strategy!r}.")
            key = dataset, strategy
            if key in seen:
                raise ValueError(f"Duplicate summary row: {dataset}/{strategy}.")
            seen.add(key)
            meta = _metadata(raw)
            if metadata.setdefault(dataset, meta) != meta:
                raise ValueError(f"Inconsistent metadata for {dataset}.")
            if cases.setdefault(meta[:4], dataset) != dataset:
                raise ValueError(f"Duplicate structured case: {meta[:4]}.")
            repeats = _integer(raw, "repeats")
            counts = {name: _integer(raw, name) for name in COUNTS}
            if repeats < 1 or counts["num_simplices"] < 1:
                raise ValueError(f"Empty case: {dataset}/{strategy}.")
            if counts["num_criticals"] > counts["num_simplices"]:
                raise ValueError(f"Too many critical simplices: {dataset}/{strategy}.")
            metrics = {}
            for name in TIMES + RATIOS:
                median, low, high = (_number(raw, name + suffix)
                                     for suffix in ("_median", "_q1", "_q3"))
                if not low <= median <= high:
                    raise ValueError(f"Unordered quartiles for {dataset}/{strategy}/{name}.")
                if (name in RATIOS or name == "total_seconds") and low <= 0:
                    raise ValueError(f"Expected positive {name} for {dataset}/{strategy}.")
                metrics[name] = Statistic(median, low, high)
            rows.append(SummaryRow(dataset, strategy, *meta, repeats, counts, metrics))
    if not rows:
        raise ValueError("The summary CSV is empty.")
    for dataset in metadata:
        group = [row for row in rows if row.dataset == dataset]
        missing = set(METHODS) - {row.strategy for row in group}
        if missing:
            raise ValueError(f"Incomplete summary for {dataset}: missing {', '.join(sorted(missing))}.")
        if len({row.counts["num_simplices"] for row in group}) != 1:
            raise ValueError(f"Inconsistent simplex counts for {dataset}.")
    if len({row.repeats for row in rows}) != 1:
        raise ValueError("All summary rows must have the same repeat count.")
    for condition in conditions(rows):
        seeds = {row.data_seed for row in rows if row.condition == condition}
        expected = {0} if condition[0] == "flat-grid" else {0, 1, 2}
        if seeds != expected:
            raise ValueError(f"Incomplete data seeds for {condition}: expected {sorted(expected)}.")
    return rows


def conditions(rows: Iterable[SummaryRow]) -> list[Condition]:
    return sorted({row.condition for row in rows},
                  key=lambda key: (FAMILIES.index(key[0]), key[1], key[2]))


def _range(values: Iterable[float]) -> Statistic:
    values = list(values)
    return Statistic(statistics.median(values), min(values), max(values))


def summarize_ratios(rows: list[SummaryRow], condition: Condition,
                     strategy: str, metric: str) -> Statistic:
    """Aggregate supplied paired-ratio medians, never ratios of median times."""
    return _range(row.metrics[metric].median for row in rows
                  if row.condition == condition and row.strategy == strategy)


def reducer_medians(path: Path, rows: list[SummaryRow]) -> dict[CaseKey, float] | None:
    if not path.exists():
        return None
    lookup = {(row.dataset, row.strategy): row for row in rows}
    groups: dict[CaseKey, list[float]] = {}
    seen = set()
    with path.open(newline="", encoding="utf-8") as stream:
        for raw in csv.DictReader(stream):
            key = raw.get("dataset", ""), raw.get("strategy", "")
            repeat = _integer(raw, "repeat")
            identity = *key, repeat
            if key not in lookup or identity in seen:
                raise ValueError(f"Unknown or duplicate sample: {identity}.")
            row = lookup[key]
            if repeat >= row.repeats:
                raise ValueError(f"Invalid sample repeat: {identity}.")
            if _metadata(raw) != (row.family, row.size, row.levels, row.data_seed, row.actual_levels):
                raise ValueError(f"Inconsistent sample metadata for {identity}.")
            if "barcode_matches" in raw and raw["barcode_matches"] != "true":
                raise ValueError(f"Barcode mismatch for {identity}.")
            seen.add(identity)
            groups.setdefault(key, []).append(_number(raw, "setup_seconds") + _number(raw, "reduce_seconds"))
    if any(len(groups.get(key, [])) != row.repeats for key, row in lookup.items()):
        raise ValueError("Sample counts do not match summary repeat counts.")
    return {key: statistics.median(values) for key, values in groups.items()}


def _method(strategy: str) -> str:
    return r"\texttt{" + ("same-level" if strategy == "same-level-reduction" else strategy) + "}"


def _format_range(value: Statistic, count: int) -> str:
    if count == 1:
        return f"{value.median:.2f}"
    return r"\structuredrange" + "".join("{" + f"{x:.2f}" + "}"
                                           for x in (value.median, value.low, value.high))


def _percent(value: float) -> str:
    return f"{value:.3g}" if 0 < value < 1 else f"{value:.1f}"


def _volume(value: float) -> str:
    return f"{value:.3g}" if 0 < value < 0.1 else f"{value:.3f}"


def _table(columns: str, header: str, body: list[str], caption: str, label: str) -> str:
    return "\n".join([
        "% Generated by tools/render_structured_ablation.py; do not edit by hand.",
        r"\begin{table*}[t]", r"\centering", r"\begingroup", r"\scriptsize",
        r"\setlength{\tabcolsep}{3pt}",
        r"\renewcommand{\arraystretch}{1.3}",
        r"\providecommand{\structuredrange}[3]{\shortstack[c]{#1\\[-0.25ex]{\tiny #2--#3}}}",
        r"\begin{tabular}{" + columns + "}", r"\toprule", header + r" \\",
        r"\midrule", *body, r"\bottomrule", r"\end{tabular}", r"\endgroup",
        r"\caption{" + caption + "}", r"\label{" + label + "}", r"\end{table*}", "",
    ])


CAUTION = ("Exploratory measurements on a non-dedicated, shared machine; "
           "small timing differences do not establish a precise method ordering. ")
SEED_SCOPE = ("Levels are requested quantization levels. Non-flat conditions use three data seeds; "
              "flat grids use only seed zero. ")


def render_conditions(rows: list[SummaryRow]) -> str:
    body = []
    previous_family = None
    for condition in conditions(rows):
        family, size, levels = condition
        if previous_family is not None and previous_family != family:
            body.append(r"\midrule")
        previous_family = family
        controls = [row for row in rows if row.condition == condition and row.strategy == "all-critical"]
        count = len(controls)
        total_ms = 1000 * statistics.median(row.metrics["total_seconds"].median for row in controls)
        body.append(" & ".join([
            family, str(size), str(levels), str(count), f"{total_ms:.3f}",
            *(_format_range(summarize_ratios(rows, condition, method, "all_critical_over_method"), count)
              for method in MATCHED),
        ]) + r" \\")
    return _table("lrrrrcccc",
                  r"Family & Side & Levels & $N$ & All-critical (ms) & Same-level & Saturated & $f$-max & $f$-min",
                  body,
                  f"Structured-grid matching ablation ({len(rows) // len(METHODS)} cases; "
                  f"{rows[0].repeats} timing repeats per case). " + CAUTION + SEED_SCOPE
                  + "$N$ counts cases, not timing repeats. The all-critical time is the median of "
                  "case median total times across seeds. The four fixed method columns show "
                  "all-critical/method total-time ratios: the median and minimum--maximum across "
                  "seeds of repeat-paired ratio medians supplied by the summary. Ratios above one "
                  "favor matching. A flat-grid entry is a single point without a range. "
                  "Ranges measure between-seed spread, not within-case quartiles or confidence intervals; "
                  "no best-method selection is performed.", "tab:structured-matching")


def render_costs(rows: list[SummaryRow], reducers: dict[CaseKey, float] | None = None) -> str:
    body = []
    for condition in conditions(rows):
        family, size, levels = condition
        if size != 128:
            continue
        if body:
            body.append(r"\midrule")
        for strategy in ("all-critical", *MATCHED):
            group = [row for row in rows if row.condition == condition and row.strategy == strategy]
            critical = statistics.median(100 * row.counts["num_criticals"] / row.counts["num_simplices"]
                                         for row in group)
            working = statistics.median(100 * row.counts["working_set"] / row.counts["num_simplices"]
                                        for row in group)
            xor = statistics.median(row.counts["xor_input"] / row.counts["num_simplices"] for row in group)
            labels = statistics.median(row.counts["initial_labels"] / row.counts["num_simplices"]
                                       for row in group)
            build = 1000 * statistics.median(row.metrics["build_seconds"].median for row in group)
            total = 1000 * statistics.median(row.metrics["total_seconds"].median for row in group)
            reducer = (f"{1000 * statistics.median(reducers[row.dataset, strategy] for row in group):.3f}"
                       if reducers is not None else "--")
            body.append(" & ".join([
                f"{family} ({levels})", _method(strategy), _percent(critical), _percent(working),
                _volume(labels), _volume(xor),
                f"{build:.3f}", reducer, f"{total:.3f}",
                _format_range(summarize_ratios(rows, condition, strategy, "gudhi_over_method"), len(group)),
            ]) + r" \\")
    if not body:
        raise ValueError("The cost table requires side-128 conditions.")
    reducer_scope = (
        "Reducer time is the median across seeds of each case's median of repeat-wise setup plus compute "
        "from the sibling samples.csv; it is not a sum of separate stage medians. "
        if reducers is not None else
        "Reducer time is unavailable (--) because sibling samples.csv is absent; separate setup and "
        "compute medians are not added as a substitute. "
    )
    return _table("llrrrrrrrc",
                  r"\shortstack{Family\\(levels)} & Method & \shortstack{Critical\\(\%)} & \shortstack{Work\\(\%)} & $S_\partial/|K|$ & XOR/$|K|$ & \shortstack{Build\\(ms)} & \shortstack{Reducer\\(ms)} & \shortstack{Total\\(ms)} & \shortstack{GUDHI/\\method}",
                  body,
                  "Stage and structural costs at side 128 for the all-critical control and all four "
                  "fixed matching methods. " + CAUTION + SEED_SCOPE
                  + "Critical and work percentages are medians of per-case critical and working-set "
                  "counts divided by the simplex count; nonzero percentages below one use "
                  "three significant digits. Initial annotation volume $S_\partial$ and XOR input volume are normalized per case by "
                  "$|K|$. Build measures sequence/reference/plan construction on a prebuilt explicit "
                  "complex, not grid generation. Build and total times are medians across seeds of "
                  "case medians. " + reducer_scope
                  + "Stage medians need not sum to the total median. GUDHI/method uses the median "
                  "and minimum--maximum across seeds of supplied repeat-paired ratio medians; "
                  "flat-grid ratios are single points without ranges. Ratios above one favor the "
                  "listed method. Ranges are neither within-case quartiles nor confidence intervals. "
                  "GUDHI uses a prebuilt initialized tree; output normalization is excluded and "
                  "the coefficient field is $\mathrm{F}_2$.", "tab:structured-costs")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        rows = read_summary(args.input)
        reducers = reducer_medians(args.input.with_name("samples.csv"), rows)
        tables = {"condition_table.tex": render_conditions(rows),
                  "cost_table.tex": render_costs(rows, reducers)}
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
    args.output_dir.mkdir(parents=True, exist_ok=True)
    for name, content in tables.items():
        (args.output_dir / name).write_text(content, encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
