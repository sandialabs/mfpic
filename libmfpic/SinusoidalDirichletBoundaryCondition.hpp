#pragma once

#include <libmfpic/DirichletBoundaryCondition.hpp>

namespace mfpic {

/**
 * @brief Dirichlet boundary condition whose value is constant in space and varies sinusoidally in time,
 * \f$ V(t) = A \sin(2 \pi f t) \f$.
 */
class SinusoidalDirichletBoundaryCondition : public DirichletBoundaryCondition {
public:
  /**
   * @brief Construct from the parameters of the sinusoid.
   *
   * @param[in] amplitude Amplitude \f$ A \f$ [V].
   * @param[in] frequency Frequency \f$ f \f$ [Hz].
   */
  SinusoidalDirichletBoundaryCondition(double amplitude, double frequency);

  virtual void apply(
    mfem::GridFunction& solution,
    const mfem::Array<int>& boundary_attribute_marker,
    double time
  ) const override;

  /**
   * @brief Potential on the boundary at a time.
   *
   * @param[in] time Simulation time [s].
   *
   * @returns Potential on the boundary [V].
   */
  double value(double time) const;

private:
  double amplitude_;
  double frequency_;
};

} // namespace mfpic
