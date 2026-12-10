#pragma once

#include <mfem/mfem.hpp>

namespace mfpic {

class DirichletBoundaryConditions {
public:
  virtual ~DirichletBoundaryConditions() = default;

  virtual mfem::Array<int> getDirichletBoundaryDofIndices() const = 0;

  /**
   * @brief Apply the boundary conditions to a grid function.
   *
   * @param[in,out] solution Grid function on which to apply the boundary conditions.
   * @param[in]     time     Simulation time at which to evaluate the boundary values.
   */
  virtual void applyBoundaryConditions(mfem::GridFunction& solution, double time) const = 0;

  virtual bool requiresRHSCompatibility() const {return false;};
};

}
