#pragma once

#include <libmfpic/BackgroundGas.hpp>
#include <libmfpic/CollisionChannel.hpp>
#include <libmfpic/CollisionOperations.hpp>
#include <libmfpic/Species.hpp>

#include <vector>

namespace mfpic {

/**
 * @brief Monte Carlo collisions (MCC) of one particle species with a background gas, using the null-collision method.
 *
 * Each step, every particle of the projectile species is tested once against the constant majorant collision frequency
 * \f$ \nu_{max} = n_g \sum_k \max_g \sigma_k(g) g \f$, bounded over relative speeds up to the fastest projectile speed
 * plus some number of  gas thermal speeds. A selected particle gets a partner velocity sampled from the gas, and the channel is
 * chosen with probability \f$ n_g \sigma_k(g) g / \nu_{max} \f$, or no collision (a null collision) otherwise. The
 * channel's process then scatters the pair. If the process leaves the partner a gas particle, its new velocity is
 * discarded, since the gas is unaffected; if the process changes the partner's species, such as with ionization,
 * the partner becomes a created particle.
 */
class MonteCarloCollisionOperations : public CollisionOperations {
public:
  /**
   * @brief Construct from the colliding species, the gas, and the collision channels.
   *
   * @param[in] projectile_species Species of the particles that collide with the gas.
   * @param[in] background_gas     Gas the particles collide with.
   * @param[in] channels           Collision channels, each a cross section and a process.
   */
  MonteCarloCollisionOperations(
    const Species& projectile_species,
    const BackgroundGas& background_gas,
    std::vector<CollisionChannel> channels
  );

  /**
   * @brief Collide the projectile species with the background gas for one step.
   *
   * @throws If the particles do not have 3 velocity dimensions.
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
  double majorantCollisionFrequency_(double max_relative_speed) const;

  Species projectile_species_;
  BackgroundGas background_gas_;
  std::vector<CollisionChannel> channels_;
  double reduced_mass_;
};

} // namespace mfpic
