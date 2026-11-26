#pragma once

#include <algorithm>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#include "morseframes/morse_reference_api.hpp"
#include "morseframes/standard_persistence.hpp"

// Benchmark controls only: the production reference reducer is unchanged.
namespace morseframes_benchmark {

using Complex = morseframes::FilteredSimplicialComplex;
using morseframes::Annotation;
using morseframes::CriticalId;
using morseframes::MorseReferenceReductionInput;

template <class Consumer>
void visit_critical_boundaries(const MorseReferenceReductionInput& input,
                               Consumer&& consume) {
  Annotation boundary;
  for (const auto& candidate : input.reduction_plan.boundary_candidates) {
    boundary.clear();
    const auto end = candidate.first_boundary_face + candidate.boundary_face_count;
    for (auto i = candidate.first_boundary_face; i < end; ++i) {
      const auto local = input.reduction_plan.boundary_annotation_faces[i].local_index;
      morseframes::xor_annotations_in_place(boundary, input.annotations.at(local));
    }
    consume(candidate.critical_id, boundary);
  }
}

inline morseframes::ReferenceReductionPlan materialize_annotation_matrix(
    const MorseReferenceReductionInput& input) {
  morseframes::ReferenceReductionPlan matrix;
  matrix.working_set = input.sequence.critical_simplices();
  matrix.zero_boundary_critical_ids = input.reduction_plan.zero_boundary_critical_ids;
  matrix.boundary_candidates.reserve(input.reduction_plan.boundary_candidates.size());
  visit_critical_boundaries(input, [&](CriticalId column, const Annotation& boundary) {
    if (boundary.empty()) {
      matrix.zero_boundary_critical_ids.push_back(column);
      return;
    }
    const auto first = matrix.boundary_annotation_faces.size();
    for (auto row : boundary) {
      // The working-set local index is the construction-order critical id.
      matrix.boundary_annotation_faces.push_back(
          {input.sequence.critical_simplices().at(row), 0, row});
    }
    matrix.boundary_candidates.push_back(
        {column, input.sequence.critical_simplices().at(column), first, boundary.size()});
  });
  matrix.boundary_face_scans = matrix.boundary_annotation_faces.size();
  return matrix;
}

inline std::vector<Annotation> identity_annotations(std::size_t count) {
  std::vector<Annotation> annotations;
  annotations.reserve(count);
  for (std::size_t i = 0; i < count; ++i) {
    annotations.push_back(Annotation{morseframes::checked_reduction_plan_critical_id(i)});
  }
  return annotations;
}

struct ColumnMatrix {
  morseframes::CriticalOrder order;
  std::vector<morseframes::MatrixColumn> columns;
  std::size_t nonzeros = 0;
};

inline ColumnMatrix materialize_column_matrix(
    const Complex& complex, const MorseReferenceReductionInput& input) {
  ColumnMatrix matrix;
  matrix.order = morseframes::build_flooding_critical_order(complex, input.sequence);
  matrix.columns.resize(matrix.order.critical_ids.size());
  visit_critical_boundaries(input, [&](CriticalId id, const Annotation& boundary) {
    const auto index = matrix.order.rank_by_id.at(id);
    auto& column = matrix.columns[index];
    column.reserve(boundary.size());
    for (auto label : boundary) {
      const auto row = matrix.order.rank_by_id.at(label);
      if (row >= index) throw std::logic_error("Non-triangular critical boundary.");
      column.push_back(morseframes::checked_reduction_plan_critical_id(row));
    }
    std::sort(column.begin(), column.end());
    matrix.nonzeros += column.size();
  });
  return matrix;
}

class ColumnReducer {
 public:
  explicit ColumnReducer(ColumnMatrix matrix)
      : matrix_(std::move(matrix)), low_to_column_(matrix_.columns.size(), invalid),
        births_(matrix_.columns.size(), 0), killed_(matrix_.columns.size(), 0) {}

  morseframes::PersistenceDiagram compute(const Complex& complex,
                                         const morseframes::MorseSequence& sequence) {
    const auto& critical = sequence.critical_simplices();
    morseframes::PersistenceDiagram diagram;
    for (std::size_t j = 0; j < matrix_.columns.size(); ++j) {
      auto column = std::move(matrix_.columns[j]);
      while (!column.empty() && low_to_column_[column.back()] != invalid) {
        morseframes::xor_columns_in_place(column, matrix_.columns[low_to_column_[column.back()]]);
      }
      if (column.empty()) {
        births_[j] = 1;
        continue;
      }
      const auto low = column.back();
      low_to_column_[low] = morseframes::checked_reduction_plan_critical_id(j);
      killed_[low] = 1;
      const auto birth = critical[matrix_.order.critical_ids[low]];
      const auto death = critical[matrix_.order.critical_ids[j]];
      diagram.finite_pairs.push_back({birth, death, complex.dimension(birth),
                                      complex.filtration(birth), complex.filtration(death)});
      matrix_.columns[j] = std::move(column);
    }
    for (std::size_t j = 0; j < births_.size(); ++j) {
      if (births_[j] && !killed_[j]) {
        const auto birth = critical[matrix_.order.critical_ids[j]];
        diagram.essential.push_back({birth, complex.dimension(birth), complex.filtration(birth)});
      }
    }
    return diagram;
  }

 private:
  static constexpr auto invalid = std::numeric_limits<std::uint32_t>::max();
  ColumnMatrix matrix_;
  std::vector<std::uint32_t> low_to_column_;
  std::vector<std::uint8_t> births_;
  std::vector<std::uint8_t> killed_;
};

inline void release_reference_input(MorseReferenceReductionInput& input) {
  std::vector<Annotation>().swap(input.annotations);
  input.reduction_plan = {};
}

}  // namespace morseframes_benchmark
