#include <libmfpic/BGKRelaxationOperations.hpp>
#include <libmfpic/BuildVarianceReductionParametersFromYaml.hpp>
#include <libmfpic/Constants.hpp>
#include <libmfpic/Euler.hpp>
#include <libmfpic/GenerateMaxwellianVelocity.hpp>
#include <libmfpic/ParticleOperations.hpp>

namespace mfpic {

BGKRelaxationOperations::BGKRelaxationOperations(
  double collision_frequency,
  const Species& species_to_relax,
  DistributionFunctionUpdate distribution_function_update
)
: collision_frequency_(collision_frequency),
  species_to_relax_(species_to_relax),
  distribution_function_update_(distribution_function_update)
{
}

void BGKRelaxationOperations::performCollisions(
  double dt,
  RandomNumberGenerator& generator,
  ParticleContainer& particles,
  ParticleOperations& particle_operations,
  const LowFidelityState* low_fidelity_state,
  const LowFidelityOperations* low_fidelity_operations
) const {

  const VarianceReductionParameters variance_reduction_parameters = particle_operations.getVarianceReductionParameters();
  const bool use_variance_reduced_moments =
    variance_reduction_parameters.strategy != VarianceReductionParameters::Strategy::None and
    variance_reduction_parameters.use_variance_reduced_bgk_moments;
  const bool fluid_is_control_variate =
    variance_reduction_parameters.strategy == VarianceReductionParameters::Strategy::EulerFluid;

  // The standard PIC moments are recomputed since the variance reduced temperature falls back to them
  ParticleMoments particle_moments;
  if (use_variance_reduced_moments and fluid_is_control_variate) {
    particle_moments = particle_operations.getVarianceReducedParticleMoments(
      particles, *low_fidelity_state, *low_fidelity_operations, true);
  }
  else if (use_variance_reduced_moments) {
    particle_moments = particle_operations.getVarianceReducedParticleMoments(particles, true);
  }
  else {
    particle_moments = particle_operations.getParticleMoments(particles);
  }
  auto number_densities = particle_moments.number_density;
  auto bulk_velocities = particle_moments.bulk_velocity;
  auto temperatures = particle_moments.temperature;

  std::uniform_real_distribution<double> uniform_unit_interval_distribution;
  const int velocity_dims = particle_operations.getVelocityDims();

  for (Particle& particle : particles) {
    if (not (particle.is_alive and particle.species == species_to_relax_)) {
      continue;
    }

    const double relaxation_probability = -std::expm1(-collision_frequency_ * dt);
    if (uniform_unit_interval_distribution(generator) < relaxation_probability) {
      const int element = particle.element;
      const mfem::Vector bulk_velocity(bulk_velocities.at(species_to_relax_).GetColumn(element), 3);
      const double temperature = temperatures.at(species_to_relax_)[element];
      const mfem::Vector old_velocity = particle.velocity;
      particle.velocity = generateMaxwellianVelocity(bulk_velocity, temperature, species_to_relax_.mass, generator,velocity_dims);

      /*
       * TODO: Neither update guards against degenerate elements, e.g. a non-positive or non-finite
       * temperature (or, for Reset, number density), or a non-finite stored value. Reset writes a NaN
       * that is overwritten at the particle's next relaxation, but LikelihoodRatio multiplies it into
       * the stored value permanently. Whether to skip the update, fall back to Reset, or fall back to
       * the standard PIC moments in such elements is still to be decided.
       */
      if (distribution_function_update_ == DistributionFunctionUpdate::LikelihoodRatio) {
        double old_squared_peculiar_speed = 0.0;
        double new_squared_peculiar_speed = 0.0;
        for (int idim = 0; idim < velocity_dims; idim++) {
          old_squared_peculiar_speed += (old_velocity(idim) - bulk_velocity(idim)) * (old_velocity(idim) - bulk_velocity(idim));
          new_squared_peculiar_speed += (particle.velocity(idim) - bulk_velocity(idim)) * (particle.velocity(idim) - bulk_velocity(idim));
        }
        const double inverse_twice_squared_thermal_speed =
          species_to_relax_.mass / (2.0 * constants::boltzmann_constant * temperature);
        particle.particle_distribution_function_value *=
          std::exp(-inverse_twice_squared_thermal_speed * (new_squared_peculiar_speed - old_squared_peculiar_speed));
      }
      else if (distribution_function_update_ == DistributionFunctionUpdate::Reset) {
        const mfem::Vector primitive_state {
          number_densities.at(species_to_relax_)(element),
          bulk_velocity(0),
          bulk_velocity(1),
          bulk_velocity(2),
          temperature};

        const mfem::Vector particle_velocity(particle.velocity.GetData(), velocity_dims);
        particle.particle_distribution_function_value = euler::evaluateMaxwellian(primitive_state, particle_velocity, species_to_relax_);
      }
    }
  }
}

} // namespace mfpic
