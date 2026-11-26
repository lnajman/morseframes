# Materialized Morse-complex controls

This standalone F2 benchmark compares three pipelines on the same prebuilt
explicit filtered simplicial complex and deterministic Morse sequence:

- `fused`: the production reference-annotation reducer, evaluating critical
  boundaries on demand from the restricted reference working set.
- `materialized-annotation`: first materialize all critical boundaries, then
  run the **same** production annotation reducer on that explicit critical
  matrix, initialized with identity annotations on critical cells.
- `materialized-column`: first materialize all critical boundaries, then use
  ordinary sparse-column reduction, reusing the core's sorted-vector XOR
  operation. Columns are consumed in place; this is not a duplicate-matrix
  memory penalty. No clearing or compression optimization is used.

The materialized annotation matrix uses the reducer's existing flat
boundary-plan representation. It is assembled directly, not converted through
an extra intermediate matrix. The column control likewise assembles columns
directly in flooding rank order. All critical columns, including empty ones,
are represented in both controls.

## Timing boundaries

Every arm starts by calling the **same** production eager-release
sequence/reference/reduction-plan builder. Its cost is timed independently in
every sample, not borrowed from another arm. Materialized methods pay for
evaluating the full unreduced Morse boundary and releasing the reference
input before reducer setup. Both annotation methods use uninstrumented
`compute()`; bookkeeping internal to the annotation store is unchanged.

`total_seconds` includes that common build, materialization when applicable,
setup, and reduction. `tail_seconds` is the actual elapsed post-build part
of the same sample, not a sum or difference of separately reported medians.
The benchmark excludes explicit input construction, output normalization,
correctness checks, and final destruction of result/reducer objects.

The shared frontend intentionally holds matching and reference construction
fixed. A purpose-built materializer could avoid some common planning work;
this is not a claim to implement the fastest possible two-stage Morse solver.
Even with the same annotation reducer, its domain and initial annotations
differ between the fused and explicit-critical-matrix arms. The comparison
tests the resulting execution organizations, not the isolated cost of
allocating a matrix.
The column control is an internal conventional reducer, not GUDHI, Ripser,
PHAT, or Discrete Morse Sandwich.

## Correctness

Each warmup and measured sample is checked outside the timers for the exact
same sequence and exact critical persistence pairs, **including zero-length
pairs and essential birth cells**. An ordinary full-complex F2 barcode is
checked before timing each case/strategy. Unit tests also compare materialized
columns against independently computed full reference maps and verify D^2=0
on single-vertex, disconnected, flat, and randomly weighted complexes, using all nine
sequence strategies. Test checks remain enabled in Release builds.
Empty input is rejected consistently with the core complex API.

## Run

No GUDHI installation is required:

```bash
cmake -S . -B build-materialization -DCMAKE_BUILD_TYPE=Release \
  -DMORSEFRAMES_BUILD_BENCHMARKS=ON -DMORSEFRAMES_BUILD_GUDHI_TOOLS=OFF
cmake --build build-materialization --target morseframes_benchmark_materialization \
  morseframes_materialization_tests
ctest --test-dir build-materialization -R materialization --output-on-failure
PYTHONPATH=python python tools/run_materialization_benchmark.py \
  --binary build-materialization/morseframes_benchmark_materialization \
  --output-dir /path/to/new-results
```

The runner defaults to the three Roadmap cases plus the 39 structured-grid
cases, the four main matching strategies, two warmup rounds, and fifteen
measured rounds. Case and strategy order are shuffled; the three arms are
shuffled within every round. Existing result directories are never overwritten.
It retains samples, stage medians/quartiles, input/source/binary hashes, CMake
configuration, and load averages. Exclusive machine idleness is not enforced;
load averages do not correct for interference.

After a complete default-protocol run, generate a standalone LaTeX table and
Markdown readout without rerunning measurements:

```bash
python tools/render_materialization_benchmark.py /path/to/new-results/summary.csv \
  --output-dir /path/to/new-results/rendered
```

The renderer also emits `materialization_compact_table.tex`, pooling the
structured inputs only after computing each input's paired-ratio median.
The full family table retains separate terrain, image-grid, and flat-grid
rows and post-build ratios. This pooling never combines raw times from
different inputs. Supply `--input-manifests` with earlier benchmark metadata
files to verify that serialized input hashes are unchanged.

`total_over_fused` and `tail_over_fused` are medians and Q1--Q3 of **within-round
quotients**. Values above one favor the fused pipeline. Across-case ranges
must not be described as repeated-run uncertainty. A zero `matrix_nnz` in a
fused row means that this arm does not materialize a matrix, not that its
critical differential is zero.
