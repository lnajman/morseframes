#!/usr/bin/env python3
"""Run the native all-critical control and matched Morse pipelines on Roadmap inputs."""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import platform
import statistics
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path

import benchmark_persistence as bench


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
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--sizes", type=int, nargs="+", default=[50, 100, 104])
    parser.add_argument("--repeats", type=int, default=15)
    parser.add_argument("--warmups", type=int, default=2)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--roadmap-cache", type=Path, default=bench.DEFAULT_ROADMAP_CACHE)
    parser.add_argument("--gudhi-version", default="3.12.0")
    args = parser.parse_args()
    if args.repeats < 1 or args.warmups < 0:
        parser.error("repeats must be positive and warmups nonnegative")
    binary = args.binary.resolve(strict=True)
    expected_module = bench.ROOT / "python" / "morseframes" / "__init__.py"
    if Path(bench.mp.__file__).resolve() != expected_module.resolve():
        raise RuntimeError("A different MorseFrames checkout was imported; use a clean Python environment.")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    metadata = {
        "platform": platform.platform(), "machine": platform.machine(),
        "processor": platform.processor(), "python": platform.python_version(),
        "coefficient_field": 2, "gudhi_version": args.gudhi_version,
        "repeats": args.repeats, "warmups": args.warmups, "shuffle_seed": args.seed,
        "binary_sha256": hashlib.sha256(binary.read_bytes()).hexdigest(),
        "compiler": subprocess.check_output(["c++", "--version"], text=True).splitlines()[0],
        "build_flags": "Release: -O3 -DNDEBUG; C++17",
        "source_sha256": {name: hashlib.sha256((bench.ROOT / name).read_bytes()).hexdigest()
                          for name in ("benchmarks/benchmark_matching_ablation.cpp",
                                       "tools/run_matching_ablation.py",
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
    for size in args.sizes:
        dataset = bench.ROADMAP_DATASETS[size]
        complex_ = bench.make_roadmap_rips(size, cache_dir=args.roadmap_cache)
        source = bench.roadmap_dataset_path(size, cache_dir=args.roadmap_cache)
        with tempfile.TemporaryDirectory(prefix="matching-ablation-") as temporary:
            input_path = Path(temporary) / "simplices.txt"
            with input_path.open("w") as stream:
                for simplex in complex_.filtration_order:
                    vertices = complex_.vertices(simplex)
                    stream.write(f"{len(vertices)} {complex_.filtration(simplex):.17g} "
                                 + " ".join(map(str, vertices)) + "\n")
            command = [str(binary), str(input_path), str(args.repeats),
                       str(args.warmups), str(args.seed)]
            print(f"Running {dataset.label}: {len(complex_)} simplexes", flush=True)
            completed = subprocess.run(command, check=True, capture_output=True, text=True)
            print(completed.stderr.strip(), flush=True)
            case_rows = list(csv.DictReader(io.StringIO(completed.stdout)))
            if len(case_rows) != args.repeats * 12:
                raise RuntimeError("Unexpected number of measured samples")
            for row in case_rows:
                if row["barcode_matches"] != "true":
                    raise RuntimeError("Barcode mismatch")
                rows.append({"dataset": dataset.label, **row})
            metadata["datasets"].append({
                "dataset": dataset.label, "simplices": len(complex_),
                "max_dimension": dataset.max_dimension,
                "source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
                "simplex_input_sha256": hashlib.sha256(input_path.read_bytes()).hexdigest(),
            })
        write_csv(args.output_dir / "samples.csv", rows)
    write_csv(args.output_dir / "summary.csv", summarize(rows))
    (args.output_dir / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print(f"Saved {len(rows)} validated timing samples to {args.output_dir}")


if __name__ == "__main__":
    main()
