#pragma once

#include <libmfpic/DirichletBoundaryCondition.hpp>

namespace mfpic {

/// Dirichlet boundary condition whose value is constant in space and time.
class ConstantDirichletBoundaryCondition : public DirichletBoundaryCondition {
public:
  /**
   * @brief Construct from the value.
   *
   * @param[in] value Potential on the boundary [V].
   */
  explicit ConstantDirichletBoundaryCondition(double value);

  virtual void apply(
    mfem::GridFunction& solution,
    const mfem::Array<int>& boundary_attribute_marker,
    double time
  ) const override;

  /// Potential on the boundary [V].
  double value() const;

private:
  double value_;
};

} // namespace mfpic
