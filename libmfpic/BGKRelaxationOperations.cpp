#include <libmfpic/BGKRelaxationOperations.hpp>
#include <libmfpic/BuildVarianceReductionParametersFromYaml.hpp>
#include <libmfpic/Euler.hpp>
#include <libmfpic/GenerateMaxwellianVelocity.hpp>
#include <libmfpic/ParticleOperations.hpp>

namespace mfpic {

BGKRelaxationOperations::BGKRelaxationOperations(double collision_frequency, const Species& species_to_relax)
: collision_frequency_(collision_frequency),
  species_to_relax_(species_to_relax)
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

  /*
   * TODO: The variance reduced number density and temperature are not guaranteed to be positive,
   * since the control variate residual weights w (1 - f_LF / f) are signed. There is currently no
   * fallback to the standard PIC moments in elements where they are not; how such a fallback should
   * relate to the Cell Limiting options is still to be decided.
   */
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
      particle.velocity = generateMaxwellianVelocity(bulk_velocity, temperature, species_to_relax_.mass, generator,velocity_dims);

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

} // namespace mfpic
