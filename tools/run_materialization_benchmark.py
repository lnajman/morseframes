#!/usr/bin/env python3
"""Run the native materialized-Morse controls without changing prior results."""

import argparse
import csv
from datetime import datetime, timezone
import hashlib
import io
import json
import os
from pathlib import Path
import platform
import random
import statistics
import subprocess
import tempfile

import benchmark_persistence as bench
from run_matching_ablation import build_case, make_cases, quantile, write_csv


ARMS = ("fused", "materialized-annotation", "materialized-column")
STRATEGIES = ("same-level-reduction", "saturated", "f-max", "f-min")
TIMES = ("build_seconds", "materialize_seconds", "setup_seconds", "reduce_seconds",
         "total_seconds", "tail_seconds")


def summarize(rows):
    groups = {}
    paired = {(r["dataset"], r["strategy"], int(r["repeat"]), r["arm"]): r for r in rows}
    for row in rows:
        groups.setdefault((row["dataset"], row["strategy"], row["arm"]), []).append(row)
    result = []
    for (dataset, strategy, arm), group in sorted(groups.items()):
        first = group[0]
        out = {"dataset": dataset, "strategy": strategy, "arm": arm,
               **{k: first[k] for k in ("family", "size", "levels", "data_seed")},
               "repeats": len(group)}
        for key in ("num_simplices", "num_criticals", "matrix_nnz"):
            values = {int(r[key]) for r in group}
            if len(values) != 1:
                raise ValueError("Nondeterministic structural metric")
            out[key] = values.pop()
        for key in TIMES:
            values = [float(r[key]) for r in group]
            for suffix, value in (("median", statistics.median(values)),
                                  ("q1", quantile(values, .25)), ("q3", quantile(values, .75))):
                out[key + "_" + suffix] = value
        for metric in ("total_seconds", "tail_seconds"):
            ratios = [float(r[metric]) / float(paired[dataset, strategy, int(r["repeat"]), "fused"][metric])
                      for r in group]
            prefix = "total_over_fused" if metric == "total_seconds" else "tail_over_fused"
            for suffix, value in (("median", statistics.median(ratios)),
                                  ("q1", quantile(ratios, .25)), ("q3", quantile(ratios, .75))):
                out[prefix + "_" + suffix] = value
        result.append(out)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--families", nargs="+", default=["roadmap-rips", "terrain", "image-grid", "flat-grid"],
                        choices=("roadmap-rips", "terrain", "image-grid", "flat-grid"))
    parser.add_argument("--roadmap-sizes", nargs="+", type=int, default=[50, 100, 104])
    parser.add_argument("--grid-sizes", nargs="+", type=int, default=[32, 64, 128])
    parser.add_argument("--levels", nargs="+", type=int, default=[4, 16])
    parser.add_argument("--data-seeds", nargs="+", type=int, default=[0, 1, 2])
    parser.add_argument("--strategies", nargs="+", choices=STRATEGIES, default=STRATEGIES)
    parser.add_argument("--repeats", type=int, default=15)
    parser.add_argument("--warmups", type=int, default=2)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--roadmap-cache", type=Path, default=bench.DEFAULT_ROADMAP_CACHE)
    args = parser.parse_args()
    if args.repeats < 1 or args.warmups < 0 or len(set(args.strategies)) != len(args.strategies):
        parser.error("Invalid repetition count or duplicate strategy")
    binary = args.binary.resolve()
    if not binary.is_file():
        parser.error("Benchmark binary not found")
    cases = []
    if "roadmap-rips" in args.families:
        cases += make_cases(["roadmap-rips"], args.roadmap_sizes)
    grids = [f for f in args.families if f != "roadmap-rips"]
    if grids:
        cases += make_cases(grids, args.grid_sizes, args.levels, args.data_seeds)
    if len({c.dataset for c in cases}) != len(cases):
        parser.error("Duplicate cases")
    rng = random.Random(args.seed)
    rng.shuffle(cases)
    args.output_dir.mkdir(parents=True, exist_ok=False)
    cache_path = binary.parent/"CMakeCache.txt"
    cache = {}
    if cache_path.exists():
        for line in cache_path.read_text().splitlines():
            if line and not line.startswith(("#", "//")) and ":" in line and "=" in line:
                key, value = line.split("=", 1)
                cache[key.split(":", 1)[0]] = value
    sources = ("benchmarks/benchmark_materialization.cpp", "benchmarks/materialized_morse.hpp",
               "tools/run_materialization_benchmark.py", "tools/benchmark_persistence.py",
               "include/morseframes/reference_persistence.hpp", "include/morseframes/standard_persistence.hpp")
    metadata = {
        "started_utc": datetime.now(timezone.utc).isoformat(), "status": "running",
        "platform": platform.platform(), "python": platform.python_version(),
        "coefficient_field": 2, "repeats": args.repeats, "warmups": args.warmups,
        "shuffle_seed": args.seed, "strategies": list(args.strategies), "arms": list(ARMS),
        "binary_sha256": hashlib.sha256(binary.read_bytes()).hexdigest(),
        "source_sha256": {p: hashlib.sha256((bench.ROOT/p).read_bytes()).hexdigest() for p in sources},
        "git_commit": subprocess.check_output(["git", "-C", str(bench.ROOT), "rev-parse", "HEAD"], text=True).strip(),
        "compiler": subprocess.check_output([cache.get("CMAKE_CXX_COMPILER", "c++"), "--version"],
                                             text=True).splitlines()[0],
        "build_configuration": {k: cache[k] for k in ("CMAKE_BUILD_TYPE", "CMAKE_CXX_COMPILER",
                                "CMAKE_CXX_FLAGS", "CMAKE_CXX_FLAGS_RELEASE", "CMAKE_OSX_ARCHITECTURES")
                                if k in cache},
        "cmake_cache_sha256": hashlib.sha256(cache_path.read_bytes()).hexdigest() if cache_path.exists() else None,
        "timing_scope": "same timed eager-release sequence/reference/plan builder for every arm; materialization, reference release, setup and compute included; prebuilt explicit input, validation, normalization and final object destruction excluded",
        "reduction": "uninstrumented compute() for both annotation arms; conventional sparse-column reducer uses production XOR merge, no clearing/compression",
        "control_scope": "same frontend deliberately held fixed; not a globally optimized Morse-materialization implementation or a GUDHI comparison",
        "validation": "every warmup/sample: exact sequence, exact critical pairs including zero-length and essentials; one ordinary full-complex barcode per case/strategy",
        "measurement_conditions": "shared workstation; exclusive idle state not enforced; load averages are not a correction",
        "ratio_convention": "materialized/fused > 1 favors fused; medians of within-round ratios, not ratios of medians",
        "datasets": [],
    }
    rows = []
    for i, case in enumerate(cases):
        complex_ = build_case(case, args.roadmap_cache)
        attrs = {"family": case.family, "size": case.size, "levels": case.levels,
                 "data_seed": case.data_seed}
        load_before = os.getloadavg()
        with tempfile.TemporaryDirectory(prefix="morse-materialization-") as temporary:
            input_path = Path(temporary)/"simplices.txt"
            with input_path.open("w") as stream:
                for simplex in complex_.filtration_order:
                    vertices = complex_.vertices(simplex)
                    stream.write(f"{len(vertices)} {complex_.filtration(simplex):.17g} "
                                 + " ".join(map(str, vertices)) + "\n")
            input_hash = hashlib.sha256(input_path.read_bytes()).hexdigest()
            strategies = list(args.strategies)
            rng.shuffle(strategies)
            print(f"[{i+1}/{len(cases)}] {case.dataset}: {len(complex_)} simplexes", flush=True)
            for strategy in strategies:
                command = [str(binary), str(input_path), str(args.repeats), str(args.warmups),
                           str(args.seed), strategy]
                completed = subprocess.run(command, check=True, capture_output=True, text=True)
                samples = list(csv.DictReader(io.StringIO(completed.stdout)))
                if len(samples) != args.repeats * len(ARMS):
                    raise RuntimeError("Unexpected sample count")
                seen = set()
                for sample in samples:
                    identity = int(sample["repeat"]), sample["arm"]
                    if (sample["strategy"] != strategy or identity in seen
                            or not 0 <= identity[0] < args.repeats or identity[1] not in ARMS
                            or sample["exact_pairs_match"] != "true" or sample["barcode_matches"] != "true"):
                        raise RuntimeError("Invalid or unvalidated sample")
                    seen.add(identity)
                    rows.append({"dataset": case.dataset, **attrs, **sample})
                print(f"  {strategy}: {len(samples)} exact-pair checks passed", flush=True)
        metadata["datasets"].append({"dataset": case.dataset, **attrs,
                                     "simplex_input_sha256": input_hash,
                                     "simplexes": len(complex_), "load_before": load_before,
                                     "load_after": os.getloadavg()})
        write_csv(args.output_dir/"samples.csv", rows)
        write_csv(args.output_dir/"summary.csv", summarize(rows))
        (args.output_dir/"metadata.json").write_text(json.dumps(metadata, indent=2)+"\n")
    metadata.update(status="complete", finished_utc=datetime.now(timezone.utc).isoformat())
    (args.output_dir/"metadata.json").write_text(json.dumps(metadata, indent=2)+"\n")
    print(f"Saved {len(rows)} exact-pair-validated samples.", flush=True)


if __name__ == "__main__":
    main()
