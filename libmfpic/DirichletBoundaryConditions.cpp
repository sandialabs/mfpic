#include <libmfpic/DirichletBoundaryConditions.hpp>
#include <libmfpic/Errors.hpp>

#include <string>

namespace mfpic {

DirichletBoundaryConditions::DirichletBoundaryConditions(
  const BoundaryAttributeToDirichletBoundaryCondition& boundary_attribute_to_dirichlet_boundary_condition,
  Discretization& discretization)
{
  if (boundary_attribute_to_dirichlet_boundary_condition.empty()) {
    constexpr int pinned_dof_index = 0;
    dirichlet_dof_indices_ = mfem::Array<int>{pinned_dof_index};
    return;
  }

  mfem::FiniteElementSpace& finite_element_space = discretization.getFeSpace();
  const mfem::Array<int>& mesh_boundary_attributes = finite_element_space.GetMesh()->bdr_attributes;
  const int max_boundary_attribute = mesh_boundary_attributes.Size() > 0 ? mesh_boundary_attributes.Max() : 0;

  std::vector<int> boundary_attributes;
  for (const auto& [boundary_attribute, boundary_condition] : boundary_attribute_to_dirichlet_boundary_condition) {
    if (boundary_attribute < 1 or boundary_attribute > max_boundary_attribute) {
      errorWithUserMessage("Field boundary condition on boundary attribute " + std::to_string(boundary_attribute) +
        ", which is not in the mesh!");
    }
    if (not boundary_condition) {
      errorWithDeveloperMessage("Field boundary condition on boundary attribute " + std::to_string(boundary_attribute) +
        " is null!");
    }
    boundary_attributes.push_back(boundary_attribute);
  }

  mfem::Array<int> boundary_attribute_is_dirichlet(max_boundary_attribute);
  boundary_attribute_is_dirichlet = false;
  for (const int boundary_attribute : boundary_attributes) {
    mfem::Array<int> boundary_attribute_marker(max_boundary_attribute);
    boundary_attribute_marker = false;
    boundary_attribute_marker[boundary_attribute - 1] = true;
    boundary_attribute_is_dirichlet[boundary_attribute - 1] = true;
    marked_boundary_conditions_.push_back(MarkedBoundaryCondition_{
      .boundary_attribute_marker = boundary_attribute_marker,
      .boundary_condition = boundary_attribute_to_dirichlet_boundary_condition.at(boundary_attribute),
    });
  }

  finite_element_space.GetEssentialTrueDofs(boundary_attribute_is_dirichlet, dirichlet_dof_indices_);
}

mfem::Array<int> DirichletBoundaryConditions::getDirichletBoundaryDofIndices() const {
  return dirichlet_dof_indices_;
}

bool DirichletBoundaryConditions::requiresRHSCompatibility() const {
  return marked_boundary_conditions_.empty();
}

void DirichletBoundaryConditions::applyBoundaryConditions(mfem::GridFunction& solution, double time) const {
  if (requiresRHSCompatibility()) {
    mfem::ConstantCoefficient zero(0.0);
    mfem::Array<int> pinned_dof_indices = dirichlet_dof_indices_;
    solution.ProjectCoefficient(zero, pinned_dof_indices);
  }
  else {
    for (const MarkedBoundaryCondition_& marked_boundary_condition : marked_boundary_conditions_) {
      marked_boundary_condition.boundary_condition->apply(solution, marked_boundary_condition.boundary_attribute_marker, time);
    }
  }
}

}
