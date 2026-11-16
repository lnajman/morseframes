# Benchmark Reproduction

This page explains how to regenerate the public benchmark artifacts in this
repository. It is meant for software reproducibility: manuscript text and
discussion notes live outside the public repository, in the private manuscript
workspace until a public preprint or published version exists.

Run commands from the repository root.

```sh
cd morseframes
```

The examples below write raw CSV, Markdown summaries, and diagnostic prose to
`../work/`. The public repository tracks the scripts and selected LaTeX table
fragments, but not the manuscript prose built from them.

Some rendering commands below intentionally write tracked files under `docs/`.
Use those commands when you want to refresh the public table fragments. If you
only want to test the workflow on a local machine, redirect the table outputs to
`../work/` or restore the tracked table fragments afterward.

## Output Policy

Tracked public artifacts:

- `docs/*_table.tex`: LaTeX table fragments used to report benchmark results.
- `tools/*.py`: benchmark, validation, and table-rendering scripts.
- `benchmarks/benchmark_gudhi_view.cpp`: native GUDHI-view benchmark.

Local or private artifacts:

- `../work/*.csv`, `../work/*.md`, `../work/*.json`: raw benchmark outputs and
  summaries.
- `docs/*_prose.tex`: generated prose fragments. These are ignored by Git and
  should be copied into the private notes repository only when needed.
- report PDFs and manuscript drafts: private-note material, not public package
  documentation.

## Quick Validation

These checks are the fastest way to confirm that the source tree is usable.

```sh
MORSEFRAMES_DISABLE_CPP_BACKEND=1 \
  python3 -m unittest discover -s python/tests -p "test_*.py"

PYTHONPATH=python python3 python/examples/quickstart.py
PYTHONPATH=python python3 python/examples/prime_field_tutorial.py --modulus 3
```

To include the native C++ backend, install the package in editable mode:

```sh
python3 -m pip install -e ".[dev]"
python3 -c "import morseframes as mf; print(mf.__version__, mf.cpp_backend_available())"
```

The C++ smoke tests are:

```sh
cmake -S . -B build
cmake --build build
ctest --test-dir build --output-on-failure
```

## Synthetic Morse vs Standard Benchmarks

The main synthetic runner is `tools/benchmark_persistence.py`. It can run one
strategy, or the default strategy portfolio with `--sequence-algorithm
portfolio`.

Small smoke run:

```sh
mkdir -p ../work
PYTHONPATH=python python3 tools/benchmark_persistence.py \
  --preset smoke \
  --sequence-algorithm portfolio \
  --format summary \
  --output ../work/benchmark_smoke_summary.txt
```

Regenerate the public synthetic scale table:

```sh
mkdir -p ../work
PYTHONPATH=python python3 -c "import morseframes as mf; print(mf.cpp_backend_available())"

PYTHONPATH=python python3 tools/benchmark_persistence.py \
  --families lower-star plateau rips \
  --sizes 48 \
  --seeds 0 1 2 \
  --repeats 3 \
  --sequence-algorithm portfolio \
  --validation-mode core \
  --format csv \
  --output ../work/synthetic_scale_size48_portfolio.csv

PYTHONPATH=python python3 tools/render_synthetic_scale_table.py \
  --input ../work/synthetic_scale_size48_portfolio.csv \
  --table-output docs/synthetic_scale_table.tex \
  --prose-output ../work/synthetic_scale_prose.tex
```

The table reports `Std/Morse`, so values above `1` mean the Morse pipeline is
faster than ordinary full-complex persistence for that row.

The tracked synthetic table is a native-backed core-mode benchmark. Before
replacing it, make sure the backend check above prints `True`; otherwise the CSV
will contain `cpp_backend=False` rows and the timing will describe the
pure-Python fallback instead of the optimized C++ backend.

## Roadmap and External Data

The benchmark runner also has Roadmap and CAM-style families:

```text
cam-s4-rips
roadmap-rips
```

Roadmap datasets are cached under `../work/roadmap-data` by default. Missing
Roadmap files are not downloaded unless requested explicitly:

```sh
PYTHONPATH=python python3 tools/benchmark_persistence.py \
  --preset roadmap \
  --sequence-algorithm portfolio \
  --download-roadmap-data \
  --time-gudhi-cam \
  --format csv \
  --output ../work/roadmap_portfolio.csv
```

Use this only when network access is acceptable.

## Standalone Matching Ablation

This control uses the compact owning complex, not the GUDHI integration.
The all-critical control, matched strategies, and ordinary reducer are compiled
with standalone GUDHI into one executable. Both engines use the field F2 and
include homology in the maximal input dimension. Every warmup and measured
barcode is checked against ordinary F2 persistence, including essential
intervals and ignoring zero-length intervals.

```sh
cmake -S . -B build-matching-ablation -DCMAKE_BUILD_TYPE=Release \
  -DMORSEFRAMES_BUILD_PYTHON=OFF \
  -DMORSEFRAMES_GUDHI_INCLUDE_DIR=/path/to/gudhi/include \
  -DMORSEFRAMES_BOOST_INCLUDE_DIR=/path/to/boost/include
cmake --build build-matching-ablation --target morseframes_benchmark_matching_ablation

PYTHONPATH=python python3 tools/run_matching_ablation.py \
  --binary build-matching-ablation/morseframes_benchmark_matching_ablation \
  --output-dir ../work/matching_ablation \
  --sizes 50 100 104 --repeats 15 --warmups 2

python3 tools/render_matching_ablation.py \
  --input ../work/matching_ablation/summary.csv \
  --output-dir ../work/matching_ablation/rendered
```

Use a clean Python environment so the input exporter imports this checkout,
not an editable installation pointing elsewhere. The exporter uses the existing
Roadmap cache; obtain missing files with the Roadmap command above first.
Plot rendering additionally needs matplotlib. Raw measurements and metadata
are written outside the package source tree.

All Morse variants use the same fused input builder, release policy, and
instrumented annotation reducer. The all-critical path emits one critical
filling per simplex in filtration order; it does not bypass annotation setup
or reduction. Matched strategies may induce different within-level orders,
so this is a control for their net construction/matching effect, not for
cancellations alone at a fixed simplex order.

Compact-complex construction, simplex-tree construction, and GUDHI filtration
initialization are excluded from timings. Morse totals include fused
sequence/reference/plan construction plus reducer setup and computation.
GUDHI totals include persistent-cohomology setup and computation. Barcode
normalization and validation are outside both timers. The executable shuffles
method order within each repetition using a recorded seed.

The summary preserves medians and linearly interpolated quartiles over the
15 repeated measurements of each case. Paired timing ratios use the same
repetition index. Portfolio ranges instead describe the observed minimum and
maximum of the three object-level median ratios; they are not timing
confidence intervals. Source and binary hashes are included in `metadata.json`.

The legacy Python GUDHI timer now explicitly sets `homology_coeff_field=2`.
Older CSVs produced before that correction used GUDHI's default field rather
than an explicit F2 setting. They must not be relabeled as F2 timings or merged
with this native, coefficient-matched protocol.

### Structured Terrain and Image Grids

The same native executable can restrict the method list and evaluate the
existing seeded terrain and image-grid generators. This separate suite does
not rerun or overwrite the Roadmap records:

```sh
PYTHONPATH=python python3 tools/run_matching_ablation.py \
  --binary build-matching-ablation/morseframes_benchmark_matching_ablation \
  --families flat-grid terrain image-grid \
  --sizes 32 64 128 --levels 4 16 --data-seeds 0 1 2 \
  --repeats 15 --warmups 2 --shuffle-cases \
  --output-dir ../work/structured_matching

python3 tools/render_structured_ablation.py \
  --input ../work/structured_matching/summary.csv \
  --output-dir ../work/structured_matching/rendered
```

Each size is the number of grid vertices along one side, not the number of
simplexes. The meshes contain two alternating-diagonal triangles per grid
square, with all faces included: there are `6*n*n - 8*n + 3` simplexes for
side length `n`. The scalar values are extended to a simplex by taking their
maximum over its vertices; this defines the input filtration, not a required
lower-star decomposition of the Morse construction.

Terrain values combine smooth waves, seeded Gaussian bumps, and small noise
before quantization. Image-like values combine coarse constant regions with
a rectangle, disk, and stripe. Both are generated test families, not measured
terrain or photographic image datasets. Four and sixteen requested levels
give different plateau structures; the generator need not realize every
level. Changing the level setting can also change image geometry, so this is
not a pure re-quantization experiment on a fixed image. Methods are paired on
the exact same realized complex. A single zero-valued flat-grid control is
shared by both families at each size; duplicating it across families or seeds
would not provide independent inputs. The full selection contains 39 cases.

By default, the structured suite runs all-critical, same-level reduction,
saturated, f-max, f-min, native GUDHI, and the ordinary reducer. Methods and
case order are randomized reproducibly. Metadata records requested and actual
level counts, generator seeds, source/input hashes, and system load before and
after each case. The runner refuses to overwrite an existing `samples.csv`.

These measurements are exploratory unless the workstation is separately
reserved for idle benchmarking. Recorded load averages do not correct for
contention, cache effects, or thermal scheduling. The renderer keeps repeated
timing variability distinct from the minimum--maximum of case-level median
ratios across the three seeds. Flat-grid conditions have one input per size,
not three independent seeds.

The exploratory November 2026 run produced 4,095 measured samples with no
barcode mismatches. All four matched strategies had an observed median
all-critical/method total-time ratio above one on all 39 structured inputs.
On the twelve non-flat inputs at side 128, the f-max ratios ranged from
1.62 to 1.95. These observations complement, rather than replace, the Rips
ablation, where stronger matching did not show the same net benefit.
The generated [condition table](structured_matching_table.tex) and
[stage and annotation-cost table](structured_matching_costs.tex) retain
fixed strategy columns and distinguish between-seed ranges from timing
quartiles. Raw run records remain separate from the public code repository.

## Native GUDHI-View Benchmark

The native GUDHI benchmark compares three in-process paths on the same
`Gudhi::Simplex_tree` input:

- `Direct`: MorseFrames through a read-only `Simplex_tree` view.
- `Import`: copy into the compact owning MorseFrames complex first.
- `GUDHI`: GUDHI persistent cohomology on the original `Simplex_tree`.

This benchmark is optional because it needs GUDHI and Boost headers. Configure
them explicitly when CMake cannot find them:

```sh
cmake -S . -B build-gudhi \
  -DMORSEFRAMES_GUDHI_INCLUDE_DIR=/path/to/gudhi/include \
  -DMORSEFRAMES_BOOST_INCLUDE_DIR=/path/to/boost/include

cmake --build build-gudhi --target morseframes_benchmark_gudhi_view
```

Quick run:

```sh
mkdir -p ../work
./build-gudhi/morseframes_benchmark_gudhi_view \
  --quick \
  --repeats 3 \
  > ../work/native_gudhi_view_quick.csv

PYTHONPATH=python python3 tools/render_native_gudhi_view_table.py \
  --input ../work/native_gudhi_view_quick.csv \
  --output docs/native_gudhi_view_quick_table.tex \
  --summary

PYTHONPATH=python python3 tools/render_native_gudhi_stage_profile.py \
  --input ../work/native_gudhi_view_quick.csv \
  --table-output docs/native_gudhi_stage_profile_quick_table.tex \
  --prose-output ../work/native_gudhi_stage_profile_quick_prose.tex \
  --summary
```

Default-size repeat run:

```sh
./build-gudhi/morseframes_benchmark_gudhi_view \
  --repeats 30 \
  > ../work/native_gudhi_view_default_r30.csv

PYTHONPATH=python python3 tools/render_native_gudhi_view_table.py \
  --input ../work/native_gudhi_view_default_r30.csv \
  --output docs/native_gudhi_view_default_r30_table.tex \
  --caption-title "Native \\texttt{Gudhi::Simplex\\_tree} default benchmark." \
  --label tab:native-gudhi-view-default-r30 \
  --summary
```

Larger lean run:

```sh
./build-gudhi/morseframes_benchmark_gudhi_view \
  --large \
  --lean \
  --repeats 30 \
  > ../work/native_gudhi_large_lean_r30.csv

PYTHONPATH=python python3 tools/render_native_gudhi_view_table.py \
  --input ../work/native_gudhi_large_lean_r30.csv \
  --output docs/native_gudhi_large_lean_r30_table.tex \
  --caption-title "Native \\texttt{Gudhi::Simplex\\_tree} larger lean benchmark." \
  --label tab:native-gudhi-large-lean-r30 \
  --summary
```

In these tables, `GUDHI/Direct < 1` means GUDHI is faster end-to-end, while
`GUDHI/Reducer > 1` means the Morse reducer kernel alone is faster than GUDHI
persistence after the Morse input has already been built.

## Prime-Field Overhead

Prime-field coefficient experiments are generated by
`tools/benchmark_prime_field_overhead.py`.

Quick local run:

```sh
mkdir -p ../work
PYTHONPATH=python python3 tools/benchmark_prime_field_overhead.py \
  --families lower-star plateau rips \
  --sizes 8 12 16 \
  --seeds 0 1 \
  --algorithms saturated f-max same-level-reduction \
  --primes 3 5 \
  --repeats 5 \
  --output-csv ../work/prime_field_overhead_quick.csv \
  --output-md ../work/prime_field_overhead_quick.md
```

Composite moduli are intentionally rejected by the barcode API; these reducers
work over fields `F_p`.

## Profile-Selection Validation

The profile-selection scripts compare cheap strategy-selection metrics against
measured portfolio timings. These runs are more expensive than the smoke tests.

Preview the commands without executing them:

```sh
PYTHONPATH=python python3 tools/run_fair_profile_validation.py \
  --validation-preset report \
  --dry-run
```

Regenerate the public validation table from fresh timings:

```sh
mkdir -p ../work
PYTHONPATH=python python3 tools/run_fair_profile_validation.py \
  --validation-preset report \
  --output-dir ../work \
  --table-output docs/profile_metric_fair_validation_table.tex \
  --prose-output ../work/profile_metric_fair_validation_prose.tex \
  --manifest-output ../work/fair_profile_validation_manifest.md
```

If CSVs already exist in `../work`, summaries can be regenerated without
rerunning timings:

```sh
PYTHONPATH=python python3 tools/run_fair_profile_validation.py \
  --validation-preset report \
  --output-dir ../work \
  --summaries-only \
  --table-output docs/profile_metric_fair_validation_table.tex \
  --prose-output ../work/profile_metric_fair_validation_prose.tex \
  --manifest-output ../work/fair_profile_validation_manifest.md
```

Selector decision and feature diagnostic tables are rendered from the validation
CSVs:

```sh
PYTHONPATH=python python3 tools/summarize_selector_decisions.py \
  --table-output ../work/profile_selector_decision_summary.txt \
  --csv-output ../work/profile_selector_decision_summary.csv \
  --latex-output docs/profile_selector_decision_summary_table.tex \
  --prose-output ../work/profile_selector_decision_summary_prose.tex

PYTHONPATH=python python3 tools/analyze_selector_features.py \
  --table-output ../work/selector_feature_diagnostic.txt \
  --csv-output ../work/selector_feature_diagnostic.csv \
  --json-output ../work/selector_feature_diagnostic.json \
  --latex-output docs/selector_feature_diagnostic_table.tex \
  --prose-output ../work/selector_feature_diagnostic_prose.tex
```

## Benchmark Summary Page

The visible compact tables in `docs/benchmark_summary.md` are generated from the
tracked LaTeX table fragments:

```sh
python3 tools/render_benchmark_summary.py
```

CI checks that this generated block is up to date:

```sh
python3 tools/render_benchmark_summary.py --check
```

## Before Committing Regenerated Results

Before committing regenerated table fragments, run:

```sh
git diff -- docs tools benchmarks
git diff --check
python3 tools/render_benchmark_summary.py --check
MORSEFRAMES_DISABLE_CPP_BACKEND=1 \
  python3 -m unittest discover -s python/tests -p "test_*.py"
```

Commit only public artifacts that are meant to be reproducible from this
repository. Keep manuscript text, discussion packages, generated prose, and PDFs
in the private notes repository.
