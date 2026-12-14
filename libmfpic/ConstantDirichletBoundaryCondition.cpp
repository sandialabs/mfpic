#include <libmfpic/ConstantDirichletBoundaryCondition.hpp>

namespace mfpic {

ConstantDirichletBoundaryCondition::ConstantDirichletBoundaryCondition(double value) : value_(value) {}

void ConstantDirichletBoundaryCondition::apply(
  mfem::GridFunction& solution,
  const mfem::Array<int>& boundary_attribute_marker,
  double /*time*/
) const {
  mfem::ConstantCoefficient constant_coefficient(value_);
  solution.ProjectBdrCoefficient(constant_coefficient, boundary_attribute_marker);
}

double ConstantDirichletBoundaryCondition::value() const {
  return value_;
}

} // namespace mfpic
