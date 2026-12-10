#pragma once

#include <libmfpic/DirichletBoundaryConditions.hpp>

namespace mfpic {

class Pinning : public DirichletBoundaryConditions {
public:
  /**
   * @brief Construct a new Pinning object
   *
   * @param index_of_pinned_node - which dof index to pin
   */
  Pinning(const int index_of_pinned_node = 0);

  /**
   * @brief Get a list of dof indices to pin
   *
   * @return mfem::Array<int> - list of dof indices to pin
   */
  virtual mfem::Array<int> getDirichletBoundaryDofIndices() const override;

  /**
   * @brief Apply pinning to a GridFunction
   *
   * @param solution - which GridFunction to pin
   * @param time - simulation time, unused because the pinned value is always zero
   */
  virtual void applyBoundaryConditions(mfem::GridFunction& solution, double time) const override;

  bool requiresRHSCompatibility() const override {return true;};

private:
  int index_of_pinned_node_;
};

}
