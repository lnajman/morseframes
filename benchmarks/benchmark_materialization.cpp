#include <algorithm>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#include "materialized_morse.hpp"
#include "morseframes/debug_checks.hpp"

namespace {
using namespace morseframes_benchmark;
using Clock = std::chrono::steady_clock;
using ExactPairs = std::vector<std::pair<morseframes::SimplexId, morseframes::SimplexId>>;

double elapsed(Clock::time_point a, Clock::time_point b) {
  return std::chrono::duration<double>(b-a).count();
}

Complex read_complex(const std::string& path) {
  std::ifstream stream(path);
  if (!stream) throw std::runtime_error("Cannot open input: " + path);
  Complex complex;
  std::size_t count;
  while (stream >> count) {
    double value;
    if (!count || !(stream >> value)) throw std::runtime_error("Invalid simplex record.");
    std::vector<morseframes::VertexId> vertices(count);
    for (auto& v : vertices) if (!(stream >> v)) throw std::runtime_error("Truncated input.");
    complex.add_simplex(std::move(vertices), value);
  }
  if (!stream.eof()) throw std::runtime_error("Malformed simplex input.");
  complex.finalize();
  return complex;
}

ExactPairs pairs(const morseframes::PersistenceDiagram& d) {
  ExactPairs result;
  for (const auto& p : d.finite_pairs) result.emplace_back(p.birth, p.death);
  std::sort(result.begin(), result.end());
  return result;
}

std::vector<morseframes::SimplexId> essentials(const morseframes::PersistenceDiagram& d) {
  std::vector<morseframes::SimplexId> result;
  for (const auto& e : d.essential) result.push_back(e.birth);
  std::sort(result.begin(), result.end());
  return result;
}

using Barcode = std::vector<std::tuple<int, double, double>>;
Barcode barcode(const morseframes::PersistenceDiagram& d) {
  Barcode result;
  for (const auto& p : d.finite_pairs) {
    if (p.birth_value < p.death_value) result.emplace_back(p.dimension, p.birth_value, p.death_value);
  }
  for (const auto& e : d.essential) result.emplace_back(e.dimension, e.birth_value,
                                                       std::numeric_limits<double>::infinity());
  std::sort(result.begin(), result.end());
  return result;
}

void check_sequence(const morseframes::MorseSequence& a, const morseframes::MorseSequence& b) {
  if (a.critical_simplices() != b.critical_simplices() || a.steps().size() != b.steps().size()) {
    throw std::logic_error("Sequence differs between benchmark arms.");
  }
  for (std::size_t i = 0; i < a.steps().size(); ++i) {
    const auto& x = a.steps()[i]; const auto& y = b.steps()[i];
    if (std::tie(x.type,x.sigma,x.tau,x.level) != std::tie(y.type,y.sigma,y.tau,y.level)) {
      throw std::logic_error("Sequence step differs between benchmark arms.");
    }
  }
}

struct Sample {
  double build = 0, materialize = 0, setup = 0, reduce = 0, total = 0;
  std::size_t nnz = 0;
  morseframes::MorseSequence sequence{0};
  morseframes::PersistenceDiagram diagram;
};

Sample run(const Complex& complex, morseframes::MorseSequenceStrategy strategy,
           const std::string& arm) {
  Sample sample;
  const auto start = Clock::now();
  auto input = morseframes::build_morse_reference_reduction_input(complex, strategy);
  const auto built = Clock::now();
  sample.build = elapsed(start, built);
  if (arm == "fused") {
    morseframes::MorseReferencePersistenceReducer reducer(
        complex, input.sequence, std::move(input.reduction_plan), std::move(input.annotations));
    const auto ready = Clock::now();
    sample.diagram = reducer.compute();
    const auto stop = Clock::now();
    sample.setup = elapsed(built, ready); sample.reduce = elapsed(ready, stop);
    sample.total = elapsed(start, stop);
  } else if (arm == "materialized-annotation") {
    auto matrix = materialize_annotation_matrix(input);
    sample.nnz = matrix.boundary_annotation_faces.size();
    release_reference_input(input);
    const auto formed = Clock::now();
    auto annotations = identity_annotations(input.sequence.critical_simplices().size());
    morseframes::MorseReferencePersistenceReducer reducer(
        complex, input.sequence, std::move(matrix), std::move(annotations));
    const auto ready = Clock::now();
    sample.diagram = reducer.compute();
    const auto stop = Clock::now();
    sample.materialize = elapsed(built, formed); sample.setup = elapsed(formed, ready);
    sample.reduce = elapsed(ready, stop); sample.total = elapsed(start, stop);
  } else if (arm == "materialized-column") {
    auto matrix = materialize_column_matrix(complex, input);
    sample.nnz = matrix.nonzeros;
    release_reference_input(input);
    const auto formed = Clock::now();
    ColumnReducer reducer(std::move(matrix));
    const auto ready = Clock::now();
    sample.diagram = reducer.compute(complex, input.sequence);
    const auto stop = Clock::now();
    sample.materialize = elapsed(built, formed); sample.setup = elapsed(formed, ready);
    sample.reduce = elapsed(ready, stop); sample.total = elapsed(start, stop);
  } else {
    throw std::invalid_argument("Unknown arm.");
  }
  sample.sequence = std::move(input.sequence);
  return sample;
}
}  // namespace

int main(int argc, char** argv) {
  try {
    if (argc < 2 || argc > 6) throw std::invalid_argument(
        "Usage: benchmark_materialization INPUT [REPEATS=15] [WARMUPS=2] [SEED=0] [STRATEGY=saturated]");
    const int repeats = argc > 2 ? std::stoi(argv[2]) : 15;
    const int warmups = argc > 3 ? std::stoi(argv[3]) : 2;
    if (repeats < 1 || warmups < 0) throw std::invalid_argument("Invalid repeat count.");
    std::mt19937 random(argc > 4 ? static_cast<unsigned>(std::stoul(argv[4])) : 0);
    const std::string name = argc > 5 ? argv[5] : "saturated";
    const auto strategy = morseframes::morse_sequence_strategy_from_name(name);
    const auto complex = read_complex(argv[1]);
    const auto expected = run(complex, strategy, "fused");
    morseframes::validate_morse_sequence(complex, expected.sequence);
    const auto expected_pairs = pairs(expected.diagram);
    const auto expected_essential = essentials(expected.diagram);
    if (barcode(expected.diagram) != barcode(morseframes::compute_standard_z2_persistence(complex))) {
      throw std::logic_error("Fused barcode differs from ordinary persistence.");
    }
    std::vector<std::string> arms{"fused", "materialized-annotation", "materialized-column"};
    std::cout << "repeat,strategy,arm,num_simplices,num_criticals,matrix_nnz,build_seconds,"
                 "materialize_seconds,setup_seconds,reduce_seconds,total_seconds,tail_seconds,"
                 "exact_pairs_match,barcode_matches\n" << std::setprecision(17);
    std::size_t nnz = std::numeric_limits<std::size_t>::max();
    for (int repeat = -warmups; repeat < repeats; ++repeat) {
      std::shuffle(arms.begin(), arms.end(), random);
      for (const auto& arm : arms) {
        const auto sample = run(complex, strategy, arm);
        check_sequence(sample.sequence, expected.sequence);
        if (pairs(sample.diagram) != expected_pairs || essentials(sample.diagram) != expected_essential) {
          throw std::logic_error("Exact critical pairing differs, including zero-length pairs.");
        }
        if (arm != "fused") {
          if (nnz != std::numeric_limits<std::size_t>::max() && nnz != sample.nnz) {
            throw std::logic_error("Materialized matrices have different nonzero counts.");
          }
          nnz = sample.nnz;
        }
        if (repeat < 0) continue;
        std::cout << repeat << ',' << name << ',' << arm << ',' << complex.size() << ','
                  << sample.sequence.critical_simplices().size() << ',' << sample.nnz << ','
                  << sample.build << ',' << sample.materialize << ',' << sample.setup << ','
                  << sample.reduce << ',' << sample.total << ',' << (sample.total-sample.build)
                  << ",true,true\n";
      }
      std::cout.flush();
    }
  } catch (const std::exception& e) {
    std::cerr << e.what() << '\n'; return 1;
  }
}
