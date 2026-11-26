#include <algorithm>
#include <iostream>
#include <random>
#include <stdexcept>
#include <utility>
#include <vector>

#include "../benchmarks/materialized_morse.hpp"
#include "morseframes/debug_checks.hpp"

namespace {
using namespace morseframes_benchmark;
using morseframes::MorseSequenceStrategy;

void require(bool value) {
  if (!value) throw std::runtime_error("Materialized Morse control test failed.");
}

auto pairs(const morseframes::PersistenceDiagram& d) {
  std::vector<std::pair<morseframes::SimplexId, morseframes::SimplexId>> result;
  for (const auto& p : d.finite_pairs) result.emplace_back(p.birth, p.death);
  std::sort(result.begin(), result.end());
  return result;
}

auto essential(const morseframes::PersistenceDiagram& d) {
  std::vector<morseframes::SimplexId> result;
  for (const auto& e : d.essential) result.push_back(e.birth);
  std::sort(result.begin(), result.end());
  return result;
}

void check(Complex complex) {
  complex.finalize();
  const std::vector<MorseSequenceStrategy> strategies{
      MorseSequenceStrategy::Saturated, MorseSequenceStrategy::SameLevelReduction,
      MorseSequenceStrategy::FMax, MorseSequenceStrategy::FMin,
      MorseSequenceStrategy::PlateauGreedy, MorseSequenceStrategy::FloodingMin,
      MorseSequenceStrategy::FloodingMax, MorseSequenceStrategy::FloodingMinMax,
      MorseSequenceStrategy::FloodingMaxMin};
  for (auto strategy : strategies) {
    auto input = morseframes::build_morse_reference_reduction_input(complex, strategy);
    morseframes::validate_morse_sequence(complex, input.sequence);
    const auto references = morseframes::MorseReferenceComputer(complex, input.sequence)
                                .compute_full_references();
    auto columns = materialize_column_matrix(complex, input);
    for (std::size_t j = 0; j < columns.columns.size(); ++j) {
      const auto critical = columns.order.critical_ids[j];
      Annotation boundary;
      for (auto face : complex.boundary(input.sequence.critical_simplices()[critical])) {
        morseframes::xor_annotations_in_place(boundary, references[face]);
      }
      morseframes::MatrixColumn expected;
      for (auto c : boundary) expected.push_back(columns.order.rank_by_id[c]);
      std::sort(expected.begin(), expected.end());
      require(expected == columns.columns[j]);
      morseframes::MatrixColumn squared;
      for (auto row : expected) morseframes::xor_columns_in_place(squared, columns.columns[row]);
      require(squared.empty());
    }
    auto plan = materialize_annotation_matrix(input);
    require(columns.nonzeros == plan.boundary_annotation_faces.size());
    morseframes::MorseReferencePersistenceReducer fused(
        complex, input.sequence, input.reduction_plan, input.annotations);
    const auto expected = fused.compute();
    morseframes::MorseReferencePersistenceReducer explicit_annotations(
        complex, input.sequence, std::move(plan),
        identity_annotations(input.sequence.critical_simplices().size()));
    const auto annotated = explicit_annotations.compute();
    ColumnReducer reducer(std::move(columns));
    const auto standard = reducer.compute(complex, input.sequence);
    require(pairs(expected) == pairs(annotated));
    require(pairs(expected) == pairs(standard));
    require(essential(expected) == essential(annotated));
    require(essential(expected) == essential(standard));
  }
}
}  // namespace

int main() {
  try {
    bool rejected_empty = false;
    try { Complex{}.finalize(); }
    catch (const std::invalid_argument&) { rejected_empty = true; }
    require(rejected_empty);
    Complex point;
    point.add_simplex({0}, 0);
    check(std::move(point));
    Complex isolated;
    isolated.add_simplex({0}, 0); isolated.add_simplex({1}, 1);
    check(std::move(isolated));
    for (unsigned seed = 0; seed < 12; ++seed) {
      std::mt19937 random(seed);
      Complex complex;
      std::vector<double> vertex(7);
      double edges[7][7]{};
      for (morseframes::VertexId i = 0; i < 7; ++i) {
        vertex[i] = seed == 0 ? 0 : random() % 3;
        complex.add_simplex({i}, vertex[i]);
      }
      for (morseframes::VertexId i = 0; i < 7; ++i) for (auto j = i+1; j < 7; ++j) {
        edges[i][j] = std::max(vertex[i], vertex[j]) + (seed == 0 ? 0 : random() % 3);
        complex.add_simplex({i,j}, edges[i][j]);
      }
      for (morseframes::VertexId i = 0; i < 7; ++i) for (auto j = i+1; j < 7; ++j) for (auto k = j+1; k < 7; ++k) {
        const auto value = std::max({edges[i][j],edges[i][k],edges[j][k]})
                           + (seed == 0 ? 0 : random() % 3);
        complex.add_simplex({i,j,k}, value);
      }
      check(std::move(complex));
    }
    std::cout << "Materialization controls: all 126 strategy/input cases passed; exact pairs and D^2=0 checked.\n";
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n'; return 1;
  }
}
