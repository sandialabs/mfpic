#pragma once

#include <libmfpic/DirichletBoundaryCondition.hpp>
#include <libmfpic/Discretization.hpp>

#include <memory>
#include <unordered_map>
#include <vector>

namespace mfpic {

/// Map from boundary attribute to the Dirichlet boundary condition on it.
using BoundaryAttributeToDirichletBoundaryCondition = std::unordered_map<int, std::shared_ptr<const DirichletBoundaryCondition>>;

class DirichletBoundaryConditions {
public:
  DirichletBoundaryConditions(
    const BoundaryAttributeToDirichletBoundaryCondition& boundary_attribute_to_dirichlet_boundary_condition,
    Discretization& discretization);

  mfem::Array<int> getDirichletBoundaryDofIndices() const;

  /**
   * @brief Apply the boundary conditions to a grid function.
   *
   * @param[in,out] solution Grid function on which to apply the boundary conditions.
   * @param[in]     time     Simulation time at which to evaluate the boundary values.
   */
  void applyBoundaryConditions(mfem::GridFunction& solution, double time) const;

  bool requiresRHSCompatibility() const;

private:
  struct MarkedBoundaryCondition_ {
    mfem::Array<int> boundary_attribute_marker;
    std::shared_ptr<const DirichletBoundaryCondition> boundary_condition;
  };

  /// list of indices that need dirichlet boundaries applied to
  mfem::Array<int> dirichlet_dof_indices_;

  /// Condition on each Dirichlet boundary attribute, with a marker selecting that attribute.
  std::vector<MarkedBoundaryCondition_> marked_boundary_conditions_;
};

}
