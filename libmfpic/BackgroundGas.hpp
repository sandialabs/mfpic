#pragma once

#include <libmfpic/RandomNumberGenerator.hpp>
#include <libmfpic/Species.hpp>

#include <mfem/mfem.hpp>

namespace mfpic {

/// Neutral gas at rest, uniform in space and constant in time, that particles collide with.
struct BackgroundGas {
  /// Species of the gas particles; only its mass matters for collisions.
  Species species;

  /// Number density of the gas [m^-3].
  double number_density = 0.0;

  /// Temperature of the gas [K].
  double temperature = 0.0;

  /**
   * @brief Sample the velocity of a gas particle from the gas's Maxwellian distribution.
   *
   * @param[in,out] generator Random number generator.
   *
   * @returns Velocity of length 3 [m/s].
   */
  mfem::Vector sampleVelocity(RandomNumberGenerator& generator) const;

  /// Thermal speed \f$ \sqrt{k_B T / m} \f$ of the gas [m/s].
  double thermalSpeed() const;
};

} // namespace mfpic
