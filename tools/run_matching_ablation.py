#!/usr/bin/env python3
"""Run native matching controls on Roadmap or structured simplicial inputs."""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import os
import platform
import random
import statistics
import subprocess
import tempfile
from collections import defaultdict
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path

import benchmark_persistence as bench


DEFAULT_METHODS = ("all-critical", "same-level-reduction", "f-max", "saturated", "f-min",
                   "plateau-greedy", "flooding-min", "flooding-max", "flooding-minmax",
                   "flooding-maxmin", "gudhi", "standard")
STRUCTURED_METHODS = ("all-critical", "same-level-reduction", "saturated", "f-max",
                      "f-min", "gudhi", "standard")


@dataclass(frozen=True)
class Case:
    dataset: str
    family: str
    size: int
    levels: int
    data_seed: int


def make_cases(families, sizes, levels=(4, 16), data_seeds=(0, 1, 2)) -> list[Case]:
    cases = []
    for family in families:
        for size in sizes:
            if family == "roadmap-rips":
                cases.append(Case(bench.ROADMAP_DATASETS[size].label, family, size, 0, 0))
            elif family == "flat-grid":
                if size < 2:
                    raise ValueError("grid side length must be at least two")
                cases.append(Case(f"flat-grid-g{size}", family, size, 1, 0))
            elif family in ("terrain", "image-grid"):
                if size < 2 or any(level < 2 for level in levels):
                    raise ValueError("structured grids need side >= 2 and levels >= 2; use flat-grid for one level")
                for level in levels:
                    for seed in data_seeds:
                        cases.append(Case(f"{family}-g{size}-L{level}-seed{seed}",
                                          family, size, level, seed))
            else:
                raise ValueError(f"Unknown family: {family}")
    if not cases or len({case.dataset for case in cases}) != len(cases):
        raise ValueError("case selection must be nonempty and contain no duplicate cases")
    return cases


def build_case(case: Case, roadmap_cache: Path):
    if case.family == "roadmap-rips":
        return bench.make_roadmap_rips(case.size, cache_dir=roadmap_cache)
    if case.family in ("terrain", "flat-grid"):
        return bench.make_terrain(case.data_seed, case.size, levels=case.levels)
    return bench.make_image_grid(case.data_seed, case.size, levels=case.levels)


def quantile(values: list[float], probability: float) -> float:
    ordered = sorted(values)
    position = (len(ordered) - 1) * probability
    lower = int(position)
    upper = min(lower + 1, len(ordered) - 1)
    return ordered[lower] + (position - lower) * (ordered[upper] - ordered[lower])


def summarize(rows: list[dict[str, str]]) -> list[dict[str, object]]:
    groups = defaultdict(list)
    by_repeat = {(row["dataset"], row["repeat"], row["strategy"]): row for row in rows}
    for row in rows:
        groups[row["dataset"], row["strategy"]].append(row)
    result = []
    metrics = ("build_seconds", "setup_seconds", "reduce_seconds", "total_seconds")
    counts = ("num_simplices", "num_criticals", "working_set", "initial_labels",
              "max_annotation", "face_scans", "xor_input", "xor_updates", "intervals")
    for (dataset, strategy), group in sorted(groups.items()):
        summary = {"dataset": dataset, "strategy": strategy, "repeats": len(group)}
        for name in ("family", "size", "levels", "data_seed", "actual_levels"):
            if name in group[0]:
                values = {row[name] for row in group}
                if len(values) != 1:
                    raise ValueError(f"Inconsistent case metadata: {dataset}/{name}")
                summary[name] = values.pop()
        for name in counts:
            values = {int(row[name]) for row in group}
            if len(values) != 1:
                raise ValueError(f"Nondeterministic structural metric: {dataset}/{strategy}/{name}")
            summary[name] = values.pop()
        for name in metrics:
            values = [float(row[name]) for row in group]
            summary[name + "_median"] = statistics.median(values)
            summary[name + "_q1"] = quantile(values, 0.25)
            summary[name + "_q3"] = quantile(values, 0.75)
        for baseline, prefix in (("gudhi", "gudhi_over_method"),
                                 ("standard", "standard_over_method"),
                                 ("all-critical", "all_critical_over_method")):
            values = [float(by_repeat[dataset, row["repeat"], baseline]["total_seconds"])
                      / float(row["total_seconds"]) for row in group]
            summary[prefix + "_median"] = statistics.median(values)
            summary[prefix + "_q1"] = quantile(values, 0.25)
            summary[prefix + "_q3"] = quantile(values, 0.75)
        result.append(summary)
    return result


def write_csv(path: Path, rows: list[dict]) -> None:
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--families", nargs="+", choices=("roadmap-rips", "flat-grid", "terrain", "image-grid"),
                        default=["roadmap-rips"])
    parser.add_argument("--sizes", type=int, nargs="+")
    parser.add_argument("--levels", type=int, nargs="+", default=[4, 16])
    parser.add_argument("--data-seeds", type=int, nargs="+", default=[0, 1, 2])
    parser.add_argument("--methods", nargs="+", choices=DEFAULT_METHODS)
    parser.add_argument("--shuffle-cases", action="store_true")
    parser.add_argument("--repeats", type=int, default=15)
    parser.add_argument("--warmups", type=int, default=2)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--roadmap-cache", type=Path, default=bench.DEFAULT_ROADMAP_CACHE)
    parser.add_argument("--gudhi-version", default="3.12.0")
    args = parser.parse_args()
    if args.repeats < 1 or args.warmups < 0:
        parser.error("repeats must be positive and warmups nonnegative")
    sizes = args.sizes or ([50, 100, 104] if args.families == ["roadmap-rips"] else [32, 64, 128])
    methods = args.methods or (DEFAULT_METHODS if args.families == ["roadmap-rips"] else STRUCTURED_METHODS)
    if len(set(methods)) != len(methods) or not {"all-critical", "gudhi", "standard"}.issubset(methods):
        parser.error("methods must be unique and include all-critical, gudhi, and standard")
    try:
        cases = make_cases(args.families, sizes, args.levels, args.data_seeds)
    except (ValueError, KeyError) as error:
        parser.error(str(error))
    if args.shuffle_cases:
        random.Random(args.seed).shuffle(cases)
    binary = args.binary.resolve(strict=True)
    expected_module = bench.ROOT / "python" / "morseframes" / "__init__.py"
    if Path(bench.mp.__file__).resolve() != expected_module.resolve():
        raise RuntimeError("A different MorseFrames checkout was imported; use a clean Python environment.")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    if (args.output_dir / "samples.csv").exists():
        parser.error("output already contains samples.csv; choose a new directory to preserve existing measurements")
    rows = []
    metadata = {
        "platform": platform.platform(), "machine": platform.machine(),
        "processor": platform.processor(), "python": platform.python_version(),
        "coefficient_field": 2, "gudhi_version": args.gudhi_version,
        "repeats": args.repeats, "warmups": args.warmups, "shuffle_seed": args.seed,
        "methods_selected": list(methods), "shuffle_cases": args.shuffle_cases,
        "started_utc": datetime.now(timezone.utc).isoformat(),
        "measurement_conditions": "exploratory workstation run; exclusive idle state not enforced; load averages recorded, not a correction for interference",
        "binary_sha256": hashlib.sha256(binary.read_bytes()).hexdigest(),
        "compiler": subprocess.check_output(["c++", "--version"], text=True).splitlines()[0],
        "build_flags": "Release: -O3 -DNDEBUG; C++17",
        "source_sha256": {name: hashlib.sha256((bench.ROOT / name).read_bytes()).hexdigest()
                          for name in ("benchmarks/benchmark_matching_ablation.cpp",
                                       "tools/run_matching_ablation.py",
                                       "tools/benchmark_persistence.py",
                                       "include/morseframes/morse_sequence.hpp",
                                       "include/morseframes/reference_persistence.hpp")},
        "git_commit": subprocess.check_output(
            ["git", "-C", str(bench.ROOT), "rev-parse", "HEAD"], text=True).strip(),
        "git_diff_sha256": hashlib.sha256(subprocess.check_output(
            ["git", "-C", str(bench.ROOT), "diff", "HEAD"])).hexdigest(),
        "timing_scope": "prebuilt explicit complex; fused sequence/reference/plan + reducer setup + compute; output normalization excluded",
        "gudhi_scope": "prebuilt initialized SimplexTree; cohomology construction + F2 setup + compute; output normalization excluded",
        "methods": "same instrumented annotation reducer and eager-release policy; no all-critical identity fast path",
        "datasets": [],
    }
    for case in cases:
        complex_ = build_case(case, args.roadmap_cache)
        attributes = {"family": case.family, "size": case.size, "levels": case.levels,
                      "data_seed": case.data_seed, "actual_levels": complex_.num_levels}
        with tempfile.TemporaryDirectory(prefix="matching-ablation-") as temporary:
            input_path = Path(temporary) / "simplices.txt"
            with input_path.open("w") as stream:
                for simplex in complex_.filtration_order:
                    vertices = complex_.vertices(simplex)
                    stream.write(f"{len(vertices)} {complex_.filtration(simplex):.17g} "
                                 + " ".join(map(str, vertices)) + "\n")
            command = [str(binary), str(input_path), str(args.repeats),
                       str(args.warmups), str(args.seed), ",".join(methods)]
            load_before = os.getloadavg() if hasattr(os, "getloadavg") else None
            print(f"Running {case.dataset}: {len(complex_)} simplexes", flush=True)
            completed = subprocess.run(command, check=True, capture_output=True, text=True)
            load_after = os.getloadavg() if hasattr(os, "getloadavg") else None
            print(completed.stderr.strip(), flush=True)
            case_rows = list(csv.DictReader(io.StringIO(completed.stdout)))
            if len(case_rows) != args.repeats * len(methods):
                raise RuntimeError("Unexpected number of measured samples")
            for row in case_rows:
                if row["barcode_matches"] != "true":
                    raise RuntimeError("Barcode mismatch")
                rows.append({"dataset": case.dataset, **attributes, **row})
            case_metadata = {
                "dataset": case.dataset, **attributes, "simplices": len(complex_),
                "max_dimension": (bench.ROADMAP_DATASETS[case.size].max_dimension
                                  if case.family == "roadmap-rips" else 2),
                "system_load_before": load_before, "system_load_after": load_after,
                "simplex_input_sha256": hashlib.sha256(input_path.read_bytes()).hexdigest(),
            }
            if case.family == "roadmap-rips":
                source = bench.roadmap_dataset_path(case.size, cache_dir=args.roadmap_cache)
                case_metadata["source_sha256"] = hashlib.sha256(source.read_bytes()).hexdigest()
            metadata["datasets"].append(case_metadata)
        write_csv(args.output_dir / "samples.csv", rows)
        (args.output_dir / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    write_csv(args.output_dir / "summary.csv", summarize(rows))
    metadata["finished_utc"] = datetime.now(timezone.utc).isoformat()
    (args.output_dir / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print(f"Saved {len(rows)} validated timing samples to {args.output_dir}")


if __name__ == "__main__":
    main()
