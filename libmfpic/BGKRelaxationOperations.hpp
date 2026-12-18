#pragma once

#include <libmfpic/CollisionOperations.hpp>
#include <libmfpic/Particle.hpp>
#include <libmfpic/Species.hpp>

#include <mfem/mfem.hpp>

#include <span>

namespace mfpic {

/**
 * @brief Operations for the Bhatnagar-Gross-Krook collision operator.
 *
 * This operator takes the form \f$ \frac{df}{dt} = \nu (f - f_0) \f$,
 * where \f$ f_0 \f$ is the equilibrium distribution
 * and \f$ \nu \f$ is the collision frequency.
 * We assume that the equilibrium distribution in each cell is a drifting Maxwellian
 * with the same number density, bulk velocity, and temperature
 * as the extant macroparticles in the cell.
 */
class BGKRelaxationOperations : public CollisionOperations {
public:
  /**
   * @brief How a relaxed particle's stored distribution function value \f$ f_i \f$ is updated.
   *
   * A relaxed particle keeps its position and draws a new velocity \f$ v' \f$ from the normalized
   * cell Maxwellian \f$ \hat M_K \f$. With \f$ n_K \f$ the element's standard PIC number density, which relaxation
   * conserves (even when \f$ \hat M_K \f$ is formed from variance reduced moments):
   * - Reset: \f$ f_i \leftarrow n_K \hat M_K(v') \f$.
   * - LikelihoodRatio: \f$ f_i \leftarrow f_i \hat M_K(v') / \hat M_K(v) \f$.
   * - SmoothedWeight: \f$ f_i \leftarrow c\, n_K \hat M_K(v') / \hat W(v') \f$, where \f$ \hat W \f$ is a
   *   ProductHistogramSmoother of the equilibrium ratios \f$ W_j = n_K \hat M_K(v_j) / f_j \f$ of the element's particles
   *   before relaxation, and the common factor \f$ c \f$ makes the weighted mean of \f$ n_K \hat M_K(v') / f_i \f$ over
   *   the element's relaxed particles 1.
   */
  enum class DistributionFunctionUpdate {
    Reset,
    LikelihoodRatio,
    SmoothedWeight
  };

  /**
   * @brief Ctor.
   *
   * @param[in] collision_frequency            Collision frequency \f$ \nu \f$.
   * @param[in] species_to_relax               Species to which to apply the BGK operator.
   * @param[in] distribution_function_update   How relaxed particles update their stored distribution function value.
   * @param[in] smoother_bins                  Bins per velocity dimension of the SmoothedWeight smoother.
   */
  BGKRelaxationOperations(
    double collision_frequency,
    const Species& species_to_relax,
    DistributionFunctionUpdate distribution_function_update = DistributionFunctionUpdate::Reset,
    int smoother_bins = 3
  );

  /**
   * @brief Apply the collision operator to the particles in place.
   *
   * @param[in]     dt                  Timestep size.
   * @param[in,out] generator           Random number generator.
   * @param[in,out] particles           Particles to which to apply collision operator.
   * @param[in,out] particle_operations Particle operations.
   * @param[in]     low_fidelity_state      Low-fidelity state used as the variance reduction control variate
   *                                        for Strategy: Euler Fluid, or nullptr if there is none.
   * @param[in]     low_fidelity_operations Operations for \p low_fidelity_state, or nullptr if there is none.
   */
  virtual void performCollisions(
    double dt,
    RandomNumberGenerator& generator,
    ParticleContainer& particles,
    ParticleOperations& particle_operations,
    const LowFidelityState* low_fidelity_state,
    const LowFidelityOperations* low_fidelity_operations
  ) const override;

private:
  /**
   * @brief Relax the particles of one element toward the Maxwellian with the given primitive state.
   *
   * @param[in,out] element_particles Particles of the relaxed species in the element.
   * @param[in]     primitive_state   Primitive state (n, u_x, u_y, u_z, T) of the Maxwellian.
   * @param[in]     dt                Timestep size.
   * @param[in,out] generator         Random number generator.
   * @param[in]     velocity_dims     Number of velocity dimensions.
   */
  void relaxParticlesInElement_(
    std::span<Particle> element_particles,
    const mfem::Vector& primitive_state,
    double dt,
    RandomNumberGenerator& generator,
    int velocity_dims
  ) const;

  /// Collision frequency \f$ \nu \f$.
  const double collision_frequency_;

  /// Species to which to apply the BGK operator.
  const Species species_to_relax_;

  /// How relaxed particles update their stored distribution function value.
  const DistributionFunctionUpdate distribution_function_update_;

  /// Bins per velocity dimension of the SmoothedWeight smoother.
  const int smoother_bins_;
};

} // namespace mfpic
