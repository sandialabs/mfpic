#include <libmfpic/BGKRelaxationOperations.hpp>
#include <libmfpic/BuildVarianceReductionParametersFromYaml.hpp>
#include <libmfpic/Constants.hpp>
#include <libmfpic/Euler.hpp>
#include <libmfpic/GenerateMaxwellianVelocity.hpp>
#include <libmfpic/ParticleOperations.hpp>
#include <libmfpic/ProductHistogramSmoother.hpp>

#include <cmath>
#include <optional>
#include <span>

namespace mfpic {

namespace {

/// Equilibrium ratios n M(v) / f of the element's particles, smoothed in velocity; empty if no ratio is usable.
std::optional<ProductHistogramSmoother> buildEquilibriumRatioSmoother(
  std::span<const Particle> element_particles,
  const mfem::Vector& primitive_state,
  const Species& species,
  int velocity_dims,
  int smoother_bins
) {
  std::vector<mfem::Vector> velocities;
  std::vector<double> weights;
  std::vector<double> equilibrium_ratios;
  for (const Particle& particle : element_particles) {
    const mfem::Vector velocity(particle.velocity.GetData(), velocity_dims);
    const double equilibrium_ratio =
      euler::evaluateMaxwellian(primitive_state, velocity, species) / particle.particle_distribution_function_value;
    if (std::isfinite(equilibrium_ratio) and equilibrium_ratio > 0.0) {
      velocities.push_back(velocity);
      weights.push_back(particle.weight);
      equilibrium_ratios.push_back(equilibrium_ratio);
    }
  }
  if (velocities.empty()) {
    return std::nullopt;
  }
  return ProductHistogramSmoother(velocities, weights, equilibrium_ratios, smoother_bins);
}

} // namespace

BGKRelaxationOperations::BGKRelaxationOperations(
  double collision_frequency,
  const Species& species_to_relax,
  DistributionFunctionUpdate distribution_function_update,
  int smoother_bins
)
: collision_frequency_(collision_frequency),
  species_to_relax_(species_to_relax),
  distribution_function_update_(distribution_function_update),
  smoother_bins_(smoother_bins)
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

  particles.sortByElementThenSpecies();

  ParticleMoments particle_moments = particle_operations.getParticleMoments(particles);
  const mfem::Vector number_densities = particle_moments.number_density.at(species_to_relax_);
  // The variance reduced moments fall back to the standard PIC moments just computed
  if (use_variance_reduced_moments and fluid_is_control_variate) {
    particle_moments = particle_operations.getVarianceReducedParticleMoments(
      particles, *low_fidelity_state, *low_fidelity_operations, false);
  }
  else if (use_variance_reduced_moments) {
    particle_moments = particle_operations.getVarianceReducedParticleMoments(particles, false);
  }
  const mfem::DenseMatrix& bulk_velocities = particle_moments.bulk_velocity.at(species_to_relax_);
  const mfem::Vector& temperatures = particle_moments.plug_in_temperature.at(species_to_relax_);

  const int num_elements = temperatures.Size();
  for (int element = 0; element < num_elements; element++) {
    const double temperature = temperatures(element);
    if (not (std::isfinite(temperature) and temperature > 0.0)) {
      continue;
    }
    const mfem::Vector primitive_state {
      number_densities(element),
      bulk_velocities(0, element),
      bulk_velocities(1, element),
      bulk_velocities(2, element),
      temperature
    };
    relaxParticlesInElement_(
      particles.particlesWithElementAndSpecies(element, species_to_relax_),
      primitive_state,
      dt,
      generator,
      particle_operations.getVelocityDims()
    );
  }
}

void BGKRelaxationOperations::relaxParticlesInElement_(
  std::span<Particle> element_particles,
  const mfem::Vector& primitive_state,
  double dt,
  RandomNumberGenerator& generator,
  int velocity_dims
) const {
  std::optional<ProductHistogramSmoother> equilibrium_ratio_smoother;
  if (distribution_function_update_ == DistributionFunctionUpdate::SmoothedWeight) {
    equilibrium_ratio_smoother = buildEquilibriumRatioSmoother(element_particles, primitive_state, species_to_relax_, velocity_dims, smoother_bins_);
  }

  const mfem::Vector bulk_velocity{
    primitive_state(euler::PrimitiveVariables::X_BULK_VELOCITY),
    primitive_state(euler::PrimitiveVariables::Y_BULK_VELOCITY),
    primitive_state(euler::PrimitiveVariables::Z_BULK_VELOCITY)
  };
  const double temperature = primitive_state(euler::PrimitiveVariables::TEMPERATURE);
  const double relaxation_probability = -std::expm1(-collision_frequency_ * dt);
  std::uniform_real_distribution<double> uniform_unit_interval_distribution;
  std::vector<bool> relaxed(element_particles.size(), false);
  double relaxed_weight = 0.0;
  double relaxed_weighted_equilibrium_ratio = 0.0;
  for (int index = 0; index < std::ssize(element_particles); index++) {
    if (uniform_unit_interval_distribution(generator) >= relaxation_probability) {
      continue;
    }
    Particle& particle = element_particles[index];
    const mfem::Vector old_velocity = particle.velocity;
    particle.velocity = generateMaxwellianVelocity(bulk_velocity, temperature, species_to_relax_.mass, generator, velocity_dims);
    const mfem::Vector particle_velocity(particle.velocity.GetData(), velocity_dims);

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
      particle.particle_distribution_function_value = euler::evaluateMaxwellian(primitive_state, particle_velocity, species_to_relax_);
    }
    else if (distribution_function_update_ == DistributionFunctionUpdate::SmoothedWeight) {
      const double equilibrium_ratio =
        equilibrium_ratio_smoother ? equilibrium_ratio_smoother->evaluate(particle_velocity) : 1.0;
      particle.particle_distribution_function_value =
        euler::evaluateMaxwellian(primitive_state, particle_velocity, species_to_relax_) / equilibrium_ratio;
      relaxed[index] = true;
      relaxed_weight += particle.weight;
      relaxed_weighted_equilibrium_ratio += particle.weight * equilibrium_ratio;
    }
  }

  const double unit_mean_scale = relaxed_weighted_equilibrium_ratio / relaxed_weight;
  if (distribution_function_update_ == DistributionFunctionUpdate::SmoothedWeight and
      std::isfinite(unit_mean_scale) and unit_mean_scale > 0.0) {
    for (size_t index = 0; index < element_particles.size(); index++) {
      if (relaxed[index]) {
        element_particles[index].particle_distribution_function_value *= unit_mean_scale;
      }
    }
  }
}

} // namespace mfpic
