#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#include <gudhi/Persistent_cohomology.h>
#include <gudhi/Simplex_tree.h>

#include "morseframes/debug_checks.hpp"
#include "morseframes/morse_reference_api.hpp"
#include "morseframes/standard_persistence.hpp"

namespace {
using Clock = std::chrono::steady_clock;
using Complex = morseframes::FilteredSimplicialComplex;
using Tree = Gudhi::Simplex_tree<>;
using Cohomology = Gudhi::persistent_cohomology::Persistent_cohomology<
    Tree, Gudhi::persistent_cohomology::Field_Zp>;
using Barcode = std::vector<std::tuple<int, double, double>>;

double seconds(Clock::time_point begin, Clock::time_point end) {
  return std::chrono::duration<double>(end - begin).count();
}

Barcode barcode(const morseframes::PersistenceDiagram& diagram) {
  Barcode result;
  for (const auto& pair : diagram.finite_pairs) {
    if (pair.birth_value < pair.death_value) {
      result.emplace_back(pair.dimension, pair.birth_value, pair.death_value);
    }
  }
  for (const auto& interval : diagram.essential) {
    result.emplace_back(interval.dimension, interval.birth_value,
                        std::numeric_limits<double>::infinity());
  }
  std::sort(result.begin(), result.end());
  return result;
}

Barcode barcode(Tree& tree, const Cohomology& persistence) {
  Barcode result;
  for (const auto& pair : persistence.get_persistent_pairs()) {
    const auto birth = std::get<0>(pair);
    const auto death = std::get<1>(pair);
    const double birth_value = tree.filtration(birth);
    const double death_value = death == tree.null_simplex()
                                  ? std::numeric_limits<double>::infinity()
                                  : tree.filtration(death);
    if (birth_value < death_value) {
      result.emplace_back(tree.dimension(birth), birth_value, death_value);
    }
  }
  std::sort(result.begin(), result.end());
  return result;
}

void require_barcode(const Barcode& actual, const Barcode& expected) {
  if (actual != expected) {
    throw std::runtime_error("Off-diagonal barcode differs from the standard F2 reducer.");
  }
}

Complex read_complex(const std::string& path) {
  std::ifstream stream(path);
  if (!stream) throw std::runtime_error("Cannot open simplex input: " + path);
  Complex complex;
  std::size_t count;
  while (stream >> count) {
    double filtration;
    if (count == 0 || !(stream >> filtration)) {
      throw std::runtime_error("Invalid simplex record.");
    }
    std::vector<morseframes::VertexId> vertices(count);
    for (auto& vertex : vertices) {
      if (!(stream >> vertex)) throw std::runtime_error("Truncated simplex record.");
    }
    complex.add_simplex(std::move(vertices), filtration);
  }
  if (!stream.eof()) throw std::runtime_error("Malformed simplex input.");
  complex.finalize();
  return complex;
}

Tree make_tree(const Complex& complex) {
  Tree tree;
  for (auto simplex : complex.filtration_order()) {
    const auto& vertices = complex.vertices(simplex);
    std::vector<Tree::Vertex_handle> converted(vertices.begin(), vertices.end());
    tree.insert_simplex_and_subfaces(converted, complex.filtration(simplex));
  }
  // Both backends start from a prepared explicit filtered complex.
  tree.initialize_filtration();
  return tree;
}

struct Sample {
  double build = 0;
  double setup = 0;
  double reduce = 0;
  double total = 0;
  std::size_t criticals = 0;
  morseframes::MorseReferenceReductionMetrics metrics;
  Barcode intervals;
};

Sample run_morse(const Complex& complex, const std::string& strategy) {
  Sample sample;
  const auto start = Clock::now();
  auto input = strategy == "all-critical"
      ? morseframes::MorseReferenceFrameBuilder(complex).build_all_critical_reduction_input()
      : morseframes::build_morse_reference_reduction_input(
            complex, morseframes::morse_sequence_strategy_from_name(strategy));
  const auto built = Clock::now();
  sample.criticals = input.sequence.critical_simplices().size();
  morseframes::MorseReferencePersistenceReducer reducer(
      complex, input.sequence, std::move(input.reduction_plan), std::move(input.annotations));
  const auto ready = Clock::now();
  auto result = reducer.compute_with_metrics();
  const auto stop = Clock::now();
  sample.build = seconds(start, built);
  sample.setup = seconds(built, ready);
  sample.reduce = seconds(ready, stop);
  sample.total = seconds(start, stop);
  sample.metrics = result.metrics;
  sample.intervals = barcode(result.diagram);
  return sample;
}

Sample run_gudhi(Tree& tree) {
  Sample sample;
  const auto start = Clock::now();
  Cohomology persistence(tree, true);
  persistence.init_coefficients(2);
  const auto ready = Clock::now();
  persistence.compute_persistent_cohomology(0.0);
  const auto stop = Clock::now();
  sample.setup = seconds(start, ready);
  sample.reduce = seconds(ready, stop);
  sample.total = seconds(start, stop);
  sample.intervals = barcode(tree, persistence);
  return sample;
}

Sample run_standard(const Complex& complex) {
  Sample sample;
  const auto start = Clock::now();
  const auto diagram = morseframes::compute_standard_z2_persistence(complex);
  const auto stop = Clock::now();
  sample.reduce = sample.total = seconds(start, stop);
  sample.intervals = barcode(diagram);
  return sample;
}
}  // namespace

int main(int argc, char** argv) {
  try {
    if (argc < 2 || argc > 6) {
      throw std::invalid_argument("Usage: benchmark_matching_ablation INPUT [REPEATS=15] [WARMUPS=2] [SEED=0] [METHODS_CSV]");
    }
    const int repeats = argc > 2 ? std::stoi(argv[2]) : 15;
    const int warmups = argc > 3 ? std::stoi(argv[3]) : 2;
    const unsigned seed = argc > 4 ? static_cast<unsigned>(std::stoul(argv[4])) : 0;
    if (repeats < 1 || warmups < 0) throw std::invalid_argument("Invalid repetition count.");
    const Complex complex = read_complex(argv[1]);
    const Barcode expected = barcode(morseframes::compute_standard_z2_persistence(complex));
    std::vector<std::string> strategies{
        "all-critical", "same-level-reduction", "f-max", "saturated", "f-min",
        "plateau-greedy", "flooding-min", "flooding-max", "flooding-minmax",
        "flooding-maxmin", "gudhi", "standard"};
    if (argc == 6) {
      const auto available = strategies;
      strategies.clear();
      std::istringstream choices(argv[5]);
      std::string choice;
      while (std::getline(choices, choice, ',')) {
        if (std::find(available.begin(), available.end(), choice) == available.end() ||
            std::find(strategies.begin(), strategies.end(), choice) != strategies.end()) {
          throw std::invalid_argument("Unknown or duplicate method: " + choice);
        }
        strategies.push_back(choice);
      }
      if (strategies.empty()) throw std::invalid_argument("No methods selected.");
    }
    std::mt19937 random(seed);
    std::cerr << "GUDHI; field=2; simplices=" << complex.size()
              << "; repeats=" << repeats << "; warmups=" << warmups << '\n';
    std::cout << "repeat,strategy,num_simplices,num_criticals,build_seconds,setup_seconds,"
                 "reduce_seconds,total_seconds,working_set,initial_labels,max_annotation,"
                 "face_scans,xor_input,xor_updates,intervals,barcode_matches\n" << std::setprecision(17);
    for (int repeat = -warmups; repeat < repeats; ++repeat) {
      std::shuffle(strategies.begin(), strategies.end(), random);
      for (const auto& strategy : strategies) {
        // A fresh tree is necessary because GUDHI persistence mutates its keys.
        // Its construction is deliberately outside the timer, as is compact input construction.
        Sample sample;
        if (strategy == "gudhi") {
          auto tree = make_tree(complex);
          sample = run_gudhi(tree);
        } else if (strategy == "standard") {
          sample = run_standard(complex);
        } else {
          sample = run_morse(complex, strategy);
        }
        require_barcode(sample.intervals, expected);
        if (repeat < 0) continue;
        const auto& metrics = sample.metrics;
        const auto& inverse = metrics.inverse_store;
        std::cout << repeat << ',' << strategy << ',' << complex.size() << ','
                  << sample.criticals << ',' << sample.build << ',' << sample.setup << ','
                  << sample.reduce << ',' << sample.total << ',' << metrics.working_set_size
                  << ',' << inverse.initial_total_annotation_size << ','
                  << inverse.initial_max_annotation_size << ',' << metrics.boundary_plan_face_scans
                  << ',' << inverse.xor_total_input_size << ',' << inverse.xor_applied
                  << ',' << sample.intervals.size() << ",true\n";
      }
      std::cout.flush();
    }
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
