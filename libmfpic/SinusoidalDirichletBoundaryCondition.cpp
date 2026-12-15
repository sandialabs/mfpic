#include <libmfpic/SinusoidalDirichletBoundaryCondition.hpp>

#include <cmath>
#include <numbers>

namespace mfpic {

SinusoidalDirichletBoundaryCondition::SinusoidalDirichletBoundaryCondition(double amplitude, double frequency)
  : amplitude_(amplitude), frequency_(frequency) {}

void SinusoidalDirichletBoundaryCondition::apply(
  mfem::GridFunction& solution,
  const mfem::Array<int>& boundary_attribute_marker,
  double time
) const {
  mfem::ConstantCoefficient value_coefficient(value(time));
  solution.ProjectBdrCoefficient(value_coefficient, boundary_attribute_marker);
}

double SinusoidalDirichletBoundaryCondition::value(double time) const {
  return amplitude_ * std::sin(2.0 * std::numbers::pi * frequency_ * time);
}

} // namespace mfpic
