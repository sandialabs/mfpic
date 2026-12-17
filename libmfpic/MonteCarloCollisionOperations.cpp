#include <libmfpic/Errors.hpp>
#include <libmfpic/Euler.hpp>
#include <libmfpic/MonteCarloCollisionOperations.hpp>
#include <libmfpic/ParticleContainer.hpp>
#include <libmfpic/ParticleOperations.hpp>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <random>

namespace mfpic {

MonteCarloCollisionOperations::MonteCarloCollisionOperations(
  const Species& projectile_species,
  const BackgroundGas& background_gas,
  std::vector<CollisionChannel> channels
)
: projectile_species_(projectile_species),
  background_gas_(background_gas),
  channels_(std::move(channels)),
  reduced_mass_(projectile_species.mass * background_gas.species.mass /
    (projectile_species.mass + background_gas.species.mass))
{
}

double MonteCarloCollisionOperations::majorantCollisionFrequency_(double max_relative_speed) const {
  double max_cross_section_times_relative_speed = 0.0;
  for (const CollisionChannel& channel : channels_) {
    max_cross_section_times_relative_speed +=
      channel.cross_section->maxCrossSectionTimesRelativeSpeed(reduced_mass_, max_relative_speed);
  }
  return background_gas_.number_density * max_cross_section_times_relative_speed;
}

void MonteCarloCollisionOperations::performCollisions(
  double dt,
  RandomNumberGenerator& generator,
  ParticleContainer& particles,
  ParticleOperations& particle_operations,
  const LowFidelityState* /*low_fidelity_state*/,
  const LowFidelityOperations* /*low_fidelity_operations*/
) const {
  if (particle_operations.getVelocityDims() != 3) {
    errorWithUserMessage("Monte Carlo Collisions require 3 velocity dimensions.");
  }

  double max_projectile_speed = 0.0;
  for (const Particle& particle : particles) {
    if (particle.is_alive and particle.species == projectile_species_) {
      max_projectile_speed = std::max(max_projectile_speed, particle.velocity.Norml2());
    }
  }
  constexpr double gas_thermal_speeds_in_relative_speed_bound = 8.0;
  const double max_relative_speed =
    max_projectile_speed + gas_thermal_speeds_in_relative_speed_bound * background_gas_.thermalSpeed();
  const double majorant_collision_frequency = majorantCollisionFrequency_(max_relative_speed);
  if (majorant_collision_frequency <= 0.0) return;
  const double candidate_probability = -std::expm1(-majorant_collision_frequency * dt);

  // TODO explore better f updates
  const ParticleMoments& moments = particle_operations.getParticleMoments(particles);
  auto resetDistributionFunctionValue = [&](const Species& species, int element, const mfem::Vector& velocity) {
    const mfem::DenseMatrix& bulk_velocity = moments.bulk_velocity.at(species);
    mfem::Vector primitive_state({
      moments.number_density.at(species)(element),
      bulk_velocity(0, element),
      bulk_velocity(1, element),
      bulk_velocity(2, element),
      moments.temperature.at(species)(element)
    });
    if (not (primitive_state(euler::PrimitiveVariables::NUMBER_DENSITY) > 0 and primitive_state(euler::PrimitiveVariables::TEMPERATURE) > 0)) {
      const mfem::DenseMatrix& projectile_species_bulk_velocity = moments.bulk_velocity.at(projectile_species_);
      primitive_state = mfem::Vector({
        moments.number_density.at(projectile_species_)(element),
        projectile_species_bulk_velocity(0, element),
        projectile_species_bulk_velocity(1, element),
        projectile_species_bulk_velocity(2, element),
        moments.temperature.at(projectile_species_)(element)
      });
    }
    return euler::evaluateMaxwellian(primitive_state, velocity, species);
  };

  std::uniform_real_distribution<double> unit_interval_distribution;
  std::vector<double> channel_collision_frequencies(channels_.size());
  ParticleContainer created_particles;
  int num_majorant_violations = 0;
  for (Particle& particle : particles) {
    if (not (particle.is_alive and particle.species == projectile_species_)) continue;
    if (unit_interval_distribution(generator) >= candidate_probability) continue;

    CollisionParticle projectile{.species = projectile_species_, .velocity = particle.velocity};
    CollisionParticle partner{.species = background_gas_.species, .velocity = background_gas_.sampleVelocity(generator)};
    const double relative_speed = projectile.velocity.DistanceTo(partner.velocity);

    double total_collision_frequency = 0.0;
    std::vector<double> channel_collision_frequencies(channels_.size());
    for (int i = 0; i < std::ssize(channels_); i++) {
      channel_collision_frequencies[i] = background_gas_.number_density *
        channels_[i].cross_section->evaluate(relative_speed, reduced_mass_) * relative_speed;
      total_collision_frequency += channel_collision_frequencies[i];
    }
    if (total_collision_frequency > majorant_collision_frequency) ++num_majorant_violations;

    const double selection = unit_interval_distribution(generator) * majorant_collision_frequency;
    double cumulative_collision_frequency = 0.0;
    for (int i = 0; i < std::ssize(channels_); i++) {
      cumulative_collision_frequency += channel_collision_frequencies[i];
      if (selection >= cumulative_collision_frequency) continue;

      std::vector<CollisionParticle> products = channels_[i].process->scatter(projectile, partner, generator);
      particle.velocity = projectile.velocity;
      particle.particle_distribution_function_value =
        resetDistributionFunctionValue(projectile_species_, particle.element, particle.velocity);
      if (partner.species != background_gas_.species) {
        products.push_back(partner);
      }

      for (const CollisionParticle& product : products) {
        created_particles.addParticle(Particle{
          .position = particle.position,
          .velocity = product.velocity,
          .element = particle.element,
          .species = product.species,
          .weight = particle.weight,
          .particle_distribution_function_value =
            resetDistributionFunctionValue(product.species, particle.element, product.velocity),
        });
      }
      break;
    }
  }

  particles.addParticles(created_particles);

  if (num_majorant_violations > 0) {
    std::cerr << "Warning: " << num_majorant_violations << " Monte Carlo collision(s) of " << projectile_species_.name
      << " exceeded the null-collision majorant this step, so their collision probability was underestimated." << std::endl;
  }
}

} // namespace mfpic
