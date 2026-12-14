#pragma once

#include <mfem/mfem.hpp>

namespace mfpic {

/// Dirichlet boundary condition on the potential over a boundary attribute, possibly varying in space and time.
class DirichletBoundaryCondition {
public:
  virtual ~DirichletBoundaryCondition() = default;

  /**
   * @brief Set the solution on the marked boundary attributes to the values this condition imposes.
   *
   * @param[in,out] solution                  Grid function whose boundary values to set.
   * @param[in]     boundary_attribute_marker Marker over boundary attributes, nonzero where this condition applies.
   * @param[in]     time                      Simulation time at which to evaluate the condition.
   */
  virtual void apply(mfem::GridFunction& solution, const mfem::Array<int>& boundary_attribute_marker, double time) const = 0;
};

} // namespace mfpic
