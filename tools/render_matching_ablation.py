#!/usr/bin/env python3
"""Render matching-ablation tables and a journal figure without running benchmarks.

The input is the summary.csv emitted by run_matching_ablation.py. If a sibling
samples.csv exists, it supplies the median of setup_seconds + reduce_seconds;
otherwise that column is explicitly reported as a sum of stage medians.
"""

from __future__ import annotations

import argparse
import csv
import math
import statistics
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable


MATCHED = (
    "same-level-reduction", "f-max", "saturated", "f-min", "flooding-min",
    "plateau-greedy", "flooding-max", "flooding-maxmin", "flooding-minmax",
)
SELECTED = ("saturated", "f-max", "f-min", "same-level-reduction")
FIGURE_STRATEGIES = ("all-critical", "same-level-reduction", "f-max", "f-min", "saturated")
ABLATION = ("all-critical", "same-level-reduction", "f-max", "saturated")
METHODS = MATCHED + ("all-critical", "gudhi", "standard")
COUNTS = (
    "num_simplices", "num_criticals", "working_set", "initial_labels",
    "max_annotation", "face_scans", "xor_input", "xor_updates", "intervals",
)
TIMES = ("build_seconds", "setup_seconds", "reduce_seconds", "total_seconds")
RATIOS = ("gudhi_over_method", "all_critical_over_method", "standard_over_method")
MACROS = (
    r"\providecommand{\ratioiqr}[3]{\shortstack[c]{#1\\[-0.25ex]{\tiny #2--#3}}}",
    r"\providecommand{\ratiorange}[3]{\shortstack[c]{#1\\[-0.25ex]{\tiny #2--#3}}}",
)


@dataclass(frozen=True)
class Statistic:
    median: float
    low: float
    high: float


@dataclass(frozen=True)
class SummaryRow:
    dataset: str
    strategy: str
    repeats: int
    counts: dict[str, int]
    metrics: dict[str, Statistic]


@dataclass(frozen=True)
class PortfolioRow:
    strategy: str
    critical_percent: float
    time_us: float
    standard_ratio: Statistic
    gudhi_ratio: Statistic
    xor_per_simplex: float


def _number(row: dict[str, str], key: str) -> float:
    try:
        value = float(row[key])
    except (KeyError, TypeError, ValueError) as exc:
        raise ValueError(f"Missing or invalid numeric column {key!r}.") from exc
    if not math.isfinite(value) or value < 0:
        raise ValueError(f"Column {key!r} must be finite and nonnegative.")
    return value


def _integer(row: dict[str, str], key: str) -> int:
    value = _number(row, key)
    if not value.is_integer():
        raise ValueError(f"Column {key!r} must be an integer.")
    return int(value)


def read_summary(path: Path) -> list[SummaryRow]:
    with path.open(newline="", encoding="utf-8") as stream:
        raw_rows = list(csv.DictReader(stream))
    result = []
    seen = set()
    for raw in raw_rows:
        dataset, strategy = raw.get("dataset", ""), raw.get("strategy", "")
        if not dataset or strategy not in METHODS:
            raise ValueError(f"Invalid dataset/strategy: {dataset!r}/{strategy!r}.")
        key = (dataset, strategy)
        if key in seen:
            raise ValueError(f"Duplicate summary row: {dataset}/{strategy}.")
        seen.add(key)
        repeats = _integer(raw, "repeats")
        counts = {name: _integer(raw, name) for name in COUNTS}
        if repeats < 1 or counts["num_simplices"] < 1:
            raise ValueError(f"Empty case: {dataset}/{strategy}.")
        if counts["num_criticals"] > counts["num_simplices"]:
            raise ValueError(f"Too many critical simplexes: {dataset}/{strategy}.")
        metrics = {}
        for name in TIMES + RATIOS:
            median, q1, q3 = (_number(raw, name + suffix) for suffix in ("_median", "_q1", "_q3"))
            if not q1 <= median <= q3:
                raise ValueError(f"Unordered quartiles for {dataset}/{strategy}/{name}.")
            if (name in RATIOS or name == "total_seconds") and q1 <= 0:
                raise ValueError(f"Expected a positive value for {dataset}/{strategy}/{name}.")
            metrics[name] = Statistic(median, q1, q3)
        result.append(SummaryRow(dataset, strategy, repeats, counts, metrics))
    if not result:
        raise ValueError("The summary CSV is empty.")
    for dataset in {row.dataset for row in result}:
        group = [row for row in result if row.dataset == dataset]
        missing = set(METHODS) - {row.strategy for row in group}
        if missing:
            raise ValueError(f"Incomplete summary for {dataset}: missing {', '.join(sorted(missing))}.")
        if len({row.counts["num_simplices"] for row in group}) != 1:
            raise ValueError(f"Inconsistent simplex counts for {dataset}.")
    if len({row.repeats for row in result}) != 1:
        raise ValueError("All summary rows must have the same repeat count.")
    return result


def datasets(rows: Iterable[SummaryRow]) -> list[str]:
    order = {name: index for index, name in enumerate(("random50-16d", "random100-4d", "senate104"))}
    return sorted({row.dataset for row in rows}, key=lambda name: (order.get(name, 3), name))


def _range(values: Iterable[float]) -> Statistic:
    values = list(values)
    return Statistic(statistics.median(values), min(values), max(values))


def summarize_portfolio(rows: list[SummaryRow], strategies: Iterable[str] = MATCHED) -> list[PortfolioRow]:
    result = []
    for strategy in strategies:
        group = [row for row in rows if row.strategy == strategy]
        result.append(PortfolioRow(
            strategy,
            statistics.fmean(100 * row.counts["num_criticals"] / row.counts["num_simplices"] for row in group),
            1e6 * statistics.fmean(row.metrics["total_seconds"].median for row in group),
            _range(row.metrics["standard_over_method"].median for row in group),
            _range(row.metrics["gudhi_over_method"].median for row in group),
            statistics.fmean(row.counts["xor_input"] / row.counts["num_simplices"] for row in group),
        ))
    return result


def _escape(text: str) -> str:
    substitutions = {"\\": r"\textbackslash{}", "_": r"\_", "%": r"\%", "&": r"\&",
                     "#": r"\#", "$": r"\$", "{": r"\{", "}": r"\}", "~": r"\textasciitilde{}", "^": r"\textasciicircum{}"}
    return "".join(substitutions.get(character, character) for character in text)


def _method(strategy: str) -> str:
    return r"\texttt{" + _escape("same-level" if strategy == "same-level-reduction" else strategy) + "}"


def _triple(statistic: Statistic, *, range_: bool = False, scale: float = 1) -> str:
    macro = "ratiorange" if range_ else "ratioiqr"
    return "\\" + macro + "".join(
        "{" + f"{value * scale:.2f}" + "}"
        for value in (statistic.median, statistic.low, statistic.high)
    )


def _table(columns: str, header: str, body: list[str], caption: str, label: str) -> str:
    return "\n".join([
        "% Generated by tools/render_matching_ablation.py; do not edit by hand.",
        *MACROS, r"\begin{table*}[t]", r"\centering", r"\scriptsize",
        r"\setlength{\tabcolsep}{3pt}", r"\begin{tabular}{" + columns + "}",
        r"\toprule", header + r" \\", r"\midrule", *body,
        r"\bottomrule", r"\end{tabular}", r"\caption{" + caption + "}",
        r"\label{" + label + "}", r"\end{table*}", "",
    ])


def render_selected(rows: list[SummaryRow]) -> str:
    lookup = {(row.dataset, row.strategy): row for row in rows}
    body = []
    for dataset in datasets(rows):
        if body:
            body.append(r"\midrule")
        gudhi = lookup[dataset, "gudhi"].metrics["total_seconds"].median * 1e6
        for strategy in SELECTED:
            row = lookup[dataset, strategy]
            count = row.counts
            body.append(" & ".join([
                r"\texttt{" + _escape(dataset) + "}", _method(strategy), f"{count['num_simplices']:,}",
                f"{100 * count['num_criticals'] / count['num_simplices']:.1f}",
                f"{1e6 * row.metrics['total_seconds'].median:,.0f}", f"{gudhi:,.0f}",
                _triple(row.metrics["gudhi_over_method"]),
            ]) + r" \\")
    return _table("llrrrrc", r"Dataset & Strategy & Simplices & Critical \% & Morse ($\mu$s) & GUDHI ($\mu$s) & GUDHI/Morse", body,
                  "Standalone backend comparison on selected Roadmap Rips complexes over "
                  + str(rows[0].repeats) + " timing repeats per case. Times are case medians. "
                  r"Ratios are medians with $Q_1$--$Q_3$ underneath of repeat-paired GUDHI/Morse times, "
                  "not ratios of median times. Both methods start from prebuilt explicit complexes; "
                  "output normalization is excluded and the GUDHI tree is initialized before timing; "
                  r"the coefficient field is $\mathbb{F}_2$.", "tab:paper-roadmap-selected")


def render_portfolio(rows: list[SummaryRow]) -> str:
    body = [" & ".join([_method(row.strategy), f"{row.critical_percent:.1f}", f"{row.time_us:,.0f}",
                           _triple(row.standard_ratio, range_=True), _triple(row.gudhi_ratio, range_=True)]) + r" \\"
            for row in summarize_portfolio(rows)]
    return _table("lrrcc", r"Strategy & Critical \% & Morse ($\mu$s) & Standard/Morse & GUDHI/Morse", body,
                  f"Strategy portfolio over {len(datasets(rows))} selected Roadmap objects. "
                  "Morse times are arithmetic means of case median times; critical percentages are "
                  "unweighted means of case percentages. Ratio entries show the median and minimum--maximum "
                  "of object-level paired-ratio medians. Ranges describe between-object spread, not "
                  "within-case quartiles or confidence intervals.", "tab:paper-roadmap-portfolio")


def render_structural(rows: list[SummaryRow]) -> str:
    body = []
    for strategy in ("same-level-reduction", "f-min", "f-max", "saturated"):
        group = [row for row in rows if row.strategy == strategy]
        means = {name: statistics.fmean(row.counts[name] / row.counts["num_simplices"] for row in group)
                 for name in ("num_criticals", "working_set", "initial_labels", "face_scans", "xor_input")}
        body.append(" & ".join([
            _method(strategy), f"{statistics.fmean(row.counts['num_simplices'] for row in group):,.0f}",
            f"{100 * means['num_criticals']:.1f}\\%", f"{100 * means['working_set']:.1f}\\%",
            f"{means['initial_labels']:.2f}", f"{means['face_scans']:.2f}", f"{means['xor_input']:.3f}",
        ]) + r" \\")
    return _table("lrrrrrr", r"Strategy & Avg. $|K|$ & $c/|K|$ & $n_\partial^+/|K|$ & $S_\partial/|K|$ & Face scans/$|K|$ & XOR input/$|K|$", body,
                  "Reference-side structural measurements on the selected Roadmap Rips objects. "
                  "Normalized values are unweighted means of per-object ratios, not ratios of pooled counts. "
                  "Face scans count planned boundary queries; XOR input counts annotation input volume "
                  "touched by pivot-elimination updates.", "tab:paper-structural-roadmap")


def reducer_medians(path: Path, rows: list[SummaryRow]) -> dict[tuple[str, str], float] | None:
    if not path.exists():
        return None
    lookup = {(row.dataset, row.strategy): row for row in rows}
    groups: dict[tuple[str, str], list[float]] = {}
    seen = set()
    with path.open(newline="", encoding="utf-8") as stream:
        for sample in csv.DictReader(stream):
            key = (sample.get("dataset", ""), sample.get("strategy", ""))
            identity = (*key, sample.get("repeat", ""))
            if key not in lookup or not identity[2] or identity in seen:
                raise ValueError(f"Unknown or duplicate sample: {identity}.")
            seen.add(identity)
            groups.setdefault(key, []).append(_number(sample, "setup_seconds") + _number(sample, "reduce_seconds"))
    if any(len(groups.get(key, [])) != row.repeats for key, row in lookup.items()):
        raise ValueError("Sample counts do not match summary repeat counts.")
    return {key: statistics.median(values) for key, values in groups.items()}


def render_ablation(rows: list[SummaryRow], reducers: dict[tuple[str, str], float] | None = None) -> str:
    lookup = {(row.dataset, row.strategy): row for row in rows}
    body = []
    for dataset in datasets(rows):
        if body:
            body.append(r"\midrule")
        for strategy in ABLATION:
            row = lookup[dataset, strategy]
            reducer = (reducers[dataset, strategy] if reducers is not None else
                       row.metrics["setup_seconds"].median + row.metrics["reduce_seconds"].median)
            body.append(" & ".join([
                r"\texttt{" + _escape(dataset) + "}", _method(strategy),
                f"{1e3 * row.metrics['build_seconds'].median:.2f}", f"{1e3 * reducer:.2f}",
                _triple(row.metrics["total_seconds"], scale=1e3),
                _triple(row.metrics["all_critical_over_method"]),
            ]) + r" \\")
    reducer_header = "Reducer (ms)" if reducers is not None else r"$\widetilde{S}+\widetilde{R}$ (ms)"
    reducer_caption = ("Reducer time is the median of repeat-wise setup plus compute times from samples.csv. "
                       if reducers is not None else "The reducer column sums the separate setup and compute medians; "
                       "the median of their sum cannot be recovered from summary.csv alone. ")
    return _table("llrrcc", "Dataset & Strategy & Build (ms) & " + reducer_header + " & Total (ms) & All-critical/method", body,
                  "Matching ablation on the same explicit filtered complexes and annotation reducer. "
                  "Build is fused sequence/reference/reduction-input construction. " + reducer_caption
                  + f"Total times and repeat-paired all-critical/method ratios show medians with $Q_1$--$Q_3$ "
                  f"underneath across {rows[0].repeats} repeats. Stage medians need not sum to the total median. "
                  "Output normalization is excluded. Ratios above one favor the displayed method.",
                  "tab:matching-ablation")


def render_figure(rows: list[SummaryRow], output_dir: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    summaries = summarize_portfolio(rows, FIGURE_STRATEGIES)
    colors = ("#606060", "#227744", "#2864a0", "#aa5533", "#80609b")
    with plt.rc_context({"font.family": "serif", "mathtext.fontset": "stix", "font.size": 9,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "svg.fonttype": "none", "pdf.fonttype": 42}):
        fig, (left, right) = plt.subplots(1, 2, figsize=(7.6, 3.0), sharey=True)
        try:
            for index, (row, color) in enumerate(zip(summaries, colors)):
                ratio = row.gudhi_ratio
                left.errorbar(ratio.median, index,
                              xerr=[[ratio.median - ratio.low], [ratio.high - ratio.median]],
                              fmt="o", color=color, capsize=3, markersize=4)
                right.barh(index, row.xor_per_simplex, height=0.52, color=color)
                right.text(1.03, index, f"{row.critical_percent:.1f}%", va="center",
                           transform=right.get_yaxis_transform(), clip_on=False)
            left.axvline(1, color="0.45", linestyle="--", linewidth=0.8)
            left.set_yticks(range(len(summaries)), ["all-critical", "same-level", "f-max", "f-min", "saturated"])
            left.set_ylim(len(summaries) - 0.4, -0.6)
            left.set_xlim(left=0)
            left.set_xlabel("GUDHI / method")
            left.set_title("(a) Median and object range", loc="left", fontsize=9, pad=12)
            right.set_xlabel(r"XOR input / $|K|$")
            right.set_title("(b) Mean normalized reducer work", loc="left", fontsize=9, pad=12)
            right.text(1.03, 1.02, "Critical", transform=right.transAxes, fontsize=8)
            right.tick_params(axis="y", left=False)
            right.set_xlim(left=0)
            for axis in (left, right):
                axis.grid(axis="x", color="0.90", linewidth=0.6)
                axis.set_axisbelow(True)
            fig.subplots_adjust(left=0.16, right=0.91, bottom=0.20, top=0.84, wspace=0.25)
            for extension in ("pdf", "svg", "png"):
                path = output_dir / f"roadmap_strategy_tradeoff.{extension}"
                fig.savefig(path, dpi=300,
                            bbox_inches="tight", facecolor="white")
                if extension == "svg":
                    path.write_text("\n".join(line.rstrip() for line in
                                            path.read_text().splitlines()) + "\n")
        finally:
            plt.close(fig)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="Completed summary CSV.")
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--no-figure", action="store_true", help="Write tables without importing matplotlib.")
    args = parser.parse_args(argv)
    rows = read_summary(args.input)
    reducers = reducer_medians(args.input.with_name("samples.csv"), rows)
    tables = {"selected_table.tex": render_selected(rows), "portfolio_table.tex": render_portfolio(rows),
              "structural_table.tex": render_structural(rows), "ablation_table.tex": render_ablation(rows, reducers)}
    args.output_dir.mkdir(parents=True, exist_ok=True)
    for name, content in tables.items():
        (args.output_dir / name).write_text(content, encoding="utf-8")
    if not args.no_figure:
        render_figure(rows, args.output_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
