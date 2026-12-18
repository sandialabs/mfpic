#include <libmfpic/BGKRelaxationOperations.hpp>
#include <libmfpic/BuildVarianceReductionParametersFromYaml.hpp>
#include <libmfpic/Constants.hpp>
#include <libmfpic/Discretization.hpp>
#include <libmfpic/Euler.hpp>
#include <libmfpic/GenerateMaxwellianVelocity.hpp>
#include <libmfpic/ParticleOperations.hpp>
#include <libmfpic/ProductHistogramSmoother.hpp>
#include <libmfpic/ReflectingParticleBoundary.hpp>

#include <gmock/gmock.h>
#include <gtest/gtest.h>
#include <mfem/mfem.hpp>

#include <ranges>

namespace {

using namespace mfpic;
using namespace ::testing;

const Species default_species{.charge = 1.0, .mass = 1.0};
const std::unordered_map<std::string, Species> one_species {{"one", default_species}};
const std::vector<std::shared_ptr<ParticleBoundaryFactory>> empty_particle_boundary_factory_list;
const std::shared_ptr<ParticleBoundaryFactory> default_reflecting_particle_boundary_factory
  = std::make_shared<ReflectingParticleBoundaryFactory>();
constexpr int num_elems = 2;
constexpr double domain_length = 1.0;
constexpr int order = 1;
mfem::Mesh mesh = mfem::Mesh::MakeCartesian1D(num_elems, domain_length);

TEST(BGKRelaxationOperations, NothingHappensToParticlesWhenTimestepIsSmallComparedToMeanCollisionTime) {
  Discretization discretization(&mesh, order);
  ParticleOperations particle_operations(
    discretization,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    one_species
  );
  ParticleContainer unrelaxed_particles;
  unrelaxed_particles.addParticle(Particle{.velocity=mfem::Vector{100, 200, 300}, .species=default_species, .weight=1.0});
  unrelaxed_particles.addParticle(Particle{.velocity=mfem::Vector{142, 834, 123}, .species=default_species, .weight=1.0});
  unrelaxed_particles.addParticle(Particle{.velocity=mfem::Vector{721, 175, 435}, .species=default_species, .weight=1.0});

  ParticleContainer relaxed_particles = unrelaxed_particles;
  constexpr double collision_frequency = 1.0;
  BGKRelaxationOperations relaxer(collision_frequency, default_species);
  constexpr double dt = 1.0e-15 / collision_frequency;
  RandomNumberGenerator generator;
  relaxer.performCollisions(dt, generator, relaxed_particles, particle_operations, nullptr, nullptr);

  ASSERT_EQ(unrelaxed_particles.numParticles(), relaxed_particles.numParticles());
  for (const auto [unrelaxed_particle, relaxed_particle] : std::views::zip(unrelaxed_particles, relaxed_particles)) {
    const mfem::Vector unrelaxed_velocity = unrelaxed_particle.velocity;
    const mfem::Vector relaxed_velocity = relaxed_particle.velocity;
    for (int idim = 0; idim < 3; idim++) {
      EXPECT_THAT(unrelaxed_velocity[idim], DoubleEq(relaxed_velocity[idim]));
    }
  }
}

TEST(BGKRelaxationOperations, EveryParticleRelaxesWhenTimestepIsLargeComparedToMeanCollisionTime) {
  Discretization discretization(&mesh, order);
  ParticleOperations particle_operations(
    discretization,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    one_species
  );
  ParticleContainer unrelaxed_particles;
  unrelaxed_particles.addParticle(Particle{.velocity=mfem::Vector{100, 200, 300}, .species=default_species, .weight=1.0});
  unrelaxed_particles.addParticle(Particle{.velocity=mfem::Vector{142, 834, 123}, .species=default_species, .weight=1.0});
  unrelaxed_particles.addParticle(Particle{.velocity=mfem::Vector{721, 175, 435}, .species=default_species, .weight=1.0});

  ParticleContainer relaxed_particles = unrelaxed_particles;
  constexpr double collision_frequency = 1.0;
  BGKRelaxationOperations relaxer(collision_frequency, default_species);
  constexpr double dt = 1.0e15 / collision_frequency;
  RandomNumberGenerator generator;
  relaxer.performCollisions(dt, generator, relaxed_particles, particle_operations, nullptr, nullptr);

  ASSERT_EQ(unrelaxed_particles.numParticles(), relaxed_particles.numParticles());
  for (const auto [unrelaxed_particle, relaxed_particle] : std::views::zip(unrelaxed_particles, relaxed_particles)) {
    const mfem::Vector unrelaxed_velocity = unrelaxed_particle.velocity;
    const mfem::Vector relaxed_velocity = relaxed_particle.velocity;
    for (int idim = 0; idim < 3; idim++) {
      EXPECT_THAT(unrelaxed_velocity[idim], Not(DoubleEq(relaxed_velocity[idim])));
    }
  }
}

TEST(BGKRelaxationOperations, FractionOfRelaxedParticlesIsAsExpected) {
  Discretization discretization(&mesh, order);
  ParticleOperations particle_operations(
    discretization,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    one_species
  );
  constexpr int num_particles = 1000;
  ParticleContainer unrelaxed_particles;
  for (int iparticle = 0; iparticle < num_particles; iparticle++) {
    unrelaxed_particles.addParticle(Particle{.velocity=mfem::Vector{iparticle, 2*iparticle, 300*iparticle}, .species=default_species, .weight=1.0});
  }

  ParticleContainer relaxed_particles = unrelaxed_particles;
  constexpr double collision_frequency = 1.0;
  BGKRelaxationOperations relaxer(collision_frequency, default_species);
  constexpr double dt = 1.0 / collision_frequency;
  RandomNumberGenerator generator;
  relaxer.performCollisions(dt, generator, relaxed_particles, particle_operations, nullptr, nullptr);

  ASSERT_EQ(unrelaxed_particles.numParticles(), relaxed_particles.numParticles());
  int num_relaxed_particles = 0;
  for (const auto [unrelaxed_particle, relaxed_particle] : std::views::zip(unrelaxed_particles, relaxed_particles)) {
    const mfem::Vector unrelaxed_velocity = unrelaxed_particle.velocity;
    const mfem::Vector relaxed_velocity = relaxed_particle.velocity;
    bool particle_is_untouched = true;
    for (int idim = 0; idim < 3; idim++) {
      particle_is_untouched = particle_is_untouched and unrelaxed_velocity[idim] == relaxed_velocity[idim];
    }
    if (not particle_is_untouched) {
      num_relaxed_particles += 1;
    }
  }
  const double relaxation_fraction = -std::expm1(-collision_frequency * dt);
  const double expected_num_relaxed_particles = num_particles * relaxation_fraction;
  const double tolerance = 0.1 * expected_num_relaxed_particles;
  EXPECT_NEAR(num_relaxed_particles, expected_num_relaxed_particles, tolerance);
}

TEST(BGKRelaxationOperations, MomentsAreApproximatelyConservedWhenAllParticlesRelax) {
  Discretization discretization(&mesh, order);
  ParticleOperations particle_operations(
    discretization,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    one_species
  );
  constexpr int num_particles = 1000;
  ParticleContainer unrelaxed_particles;
  for (int iparticle = 0; iparticle < num_particles; iparticle++) {
    unrelaxed_particles.addParticle(Particle{.velocity=mfem::Vector{iparticle, 2*iparticle, 3*iparticle}, .species=default_species, .weight=1.0});
  }

  ParticleContainer relaxed_particles = unrelaxed_particles;
  constexpr double collision_frequency = 1.0;
  BGKRelaxationOperations relaxer(collision_frequency, default_species);
  constexpr double dt = 1.0e15 / collision_frequency;
  RandomNumberGenerator generator;
  relaxer.performCollisions(dt, generator, relaxed_particles, particle_operations, nullptr, nullptr);

  ParticleMoments unrelaxed_particle_moments = particle_operations.getParticleMoments(unrelaxed_particles);
  auto computed_unrelaxed_number_density = unrelaxed_particle_moments.number_density;
  auto computed_unrelaxed_bulk_velocity = unrelaxed_particle_moments.bulk_velocity;
  auto computed_unrelaxed_temperature = unrelaxed_particle_moments.temperature;

  ParticleMoments relaxed_particle_moments = particle_operations.getParticleMoments(relaxed_particles);
  auto computed_relaxed_number_density = relaxed_particle_moments.number_density;
  auto computed_relaxed_bulk_velocity = relaxed_particle_moments.bulk_velocity;
  auto computed_relaxed_temperature = relaxed_particle_moments.temperature;


  EXPECT_EQ(unrelaxed_particles.numParticles(), relaxed_particles.numParticles());
  constexpr double relative_tolerance = 0.1;
  double unrelaxed_number_density = computed_relaxed_number_density.at(default_species)[0];
  double relaxed_number_density = computed_unrelaxed_number_density.at(default_species)[0];
  EXPECT_NEAR(relaxed_number_density, unrelaxed_number_density, relative_tolerance*unrelaxed_number_density);
  for (int idim = 0; idim < 3; idim++) {
    double unrelaxed_bulk_velocity = computed_unrelaxed_bulk_velocity.at(default_species)(idim, 0);
    double relaxed_bulk_velocity = computed_relaxed_bulk_velocity.at(default_species)(idim, 0);
    EXPECT_NEAR(relaxed_bulk_velocity, unrelaxed_bulk_velocity, relative_tolerance*unrelaxed_bulk_velocity);
  }
  double unrelaxed_temperature = computed_unrelaxed_temperature.at(default_species)[0];
  double relaxed_temperature = computed_relaxed_temperature.at(default_species)[0];
  EXPECT_NEAR(relaxed_temperature, unrelaxed_temperature, relative_tolerance*unrelaxed_temperature);
}

TEST(BGKRelaxationOperations, RelaxedParticlesUseVarianceReducedMomentsWhenRequested) {
  Discretization discretization(&mesh, order);
  ParticleOperations particle_operations(
    discretization,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    one_species
  );
  VarianceReductionParameters variance_reduction_parameters;
  variance_reduction_parameters.strategy = VarianceReductionParameters::Strategy::UniformMaxwellian;
  variance_reduction_parameters.reference_number_density = 10.0;
  variance_reduction_parameters.reference_bulk_velocity = {300.0, 400.0, 300.0};
  variance_reduction_parameters.reference_temperature = 2.5e5 * default_species.mass / constants::boltzmann_constant;
  variance_reduction_parameters.use_variance_reduced_bgk_moments = true;
  particle_operations.setVarianceReductionParameters(variance_reduction_parameters);

  const mfem::Vector reference_primitive_state {
    variance_reduction_parameters.reference_number_density,
    variance_reduction_parameters.reference_bulk_velocity[0],
    variance_reduction_parameters.reference_bulk_velocity[1],
    variance_reduction_parameters.reference_bulk_velocity[2],
    variance_reduction_parameters.reference_temperature};

  // Particles carry twice the reference phase-space density, so the variance reduced moments differ from the PIC ones
  ParticleContainer unrelaxed_particles;
  for (const mfem::Vector& velocity : {mfem::Vector{100, 200, 300}, mfem::Vector{142, 834, 123}, mfem::Vector{721, 175, 435}}) {
    const double distribution_function_value = 2.0 * euler::evaluateMaxwellian(reference_primitive_state, velocity, default_species);
    unrelaxed_particles.addParticle(Particle{
      .velocity=velocity,
      .species=default_species,
      .weight=1.0,
      .particle_distribution_function_value=distribution_function_value});
  }

  const ParticleMoments pic_moments = particle_operations.getParticleMoments(unrelaxed_particles);
  const ParticleMoments variance_reduced_moments = particle_operations.getVarianceReducedParticleMoments(unrelaxed_particles, true);
  auto primitive_state_in_first_element = [](const ParticleMoments& moments) {
    return mfem::Vector {
      moments.number_density.at(default_species)(0),
      moments.bulk_velocity.at(default_species)(0, 0),
      moments.bulk_velocity.at(default_species)(1, 0),
      moments.bulk_velocity.at(default_species)(2, 0),
      moments.plug_in_temperature.at(default_species)(0)};
  };
  const mfem::Vector pic_primitive_state = primitive_state_in_first_element(pic_moments);
  // Relaxation conserves the particles, so the stamp keeps the standard PIC number density
  mfem::Vector variance_reduced_primitive_state = primitive_state_in_first_element(variance_reduced_moments);
  variance_reduced_primitive_state(0) = pic_primitive_state(0);
  ASSERT_THAT(variance_reduced_primitive_state(4), Not(DoubleNear(pic_primitive_state(4), 1.0e-6 * pic_primitive_state(4))));

  ParticleContainer relaxed_particles = unrelaxed_particles;
  constexpr double collision_frequency = 1.0;
  BGKRelaxationOperations relaxer(collision_frequency, default_species);
  constexpr double dt = 1.0e15 / collision_frequency;
  RandomNumberGenerator generator;
  relaxer.performCollisions(dt, generator, relaxed_particles, particle_operations, nullptr, nullptr);

  ASSERT_EQ(unrelaxed_particles.numParticles(), relaxed_particles.numParticles());
  for (const Particle& relaxed_particle : relaxed_particles) {
    const double expected_value = euler::evaluateMaxwellian(variance_reduced_primitive_state, relaxed_particle.velocity, default_species);
    const double pic_value = euler::evaluateMaxwellian(pic_primitive_state, relaxed_particle.velocity, default_species);
    EXPECT_THAT(relaxed_particle.particle_distribution_function_value, DoubleNear(expected_value, 1.0e-12 * expected_value));
    EXPECT_THAT(relaxed_particle.particle_distribution_function_value, Not(DoubleNear(pic_value, 1.0e-6 * pic_value)));
  }
}

TEST(BGKRelaxationOperations, LikelihoodRatioRescalesStoredValueByRatioOfMaxwelliansAtNewAndOldVelocity) {
  Discretization discretization(&mesh, order);
  ParticleOperations particle_operations(
    discretization,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    one_species
  );
  ParticleContainer unrelaxed_particles;
  const std::vector<mfem::Vector> velocities {mfem::Vector{100, 200, 300}, mfem::Vector{142, 834, 123}, mfem::Vector{721, 175, 435}};
  const std::vector<double> distribution_function_values {2.0, 3.0, 5.0};
  for (const auto [velocity, distribution_function_value] : std::views::zip(velocities, distribution_function_values)) {
    unrelaxed_particles.addParticle(Particle{
      .velocity=velocity,
      .species=default_species,
      .weight=1.0,
      .particle_distribution_function_value=distribution_function_value});
  }

  const ParticleMoments moments = particle_operations.getParticleMoments(unrelaxed_particles);
  const mfem::Vector primitive_state {
    moments.number_density.at(default_species)(0),
    moments.bulk_velocity.at(default_species)(0, 0),
    moments.bulk_velocity.at(default_species)(1, 0),
    moments.bulk_velocity.at(default_species)(2, 0),
    moments.plug_in_temperature.at(default_species)(0)};

  ParticleContainer relaxed_particles = unrelaxed_particles;
  constexpr double collision_frequency = 1.0;
  BGKRelaxationOperations relaxer(
    collision_frequency, default_species, BGKRelaxationOperations::DistributionFunctionUpdate::LikelihoodRatio);
  constexpr double dt = 1.0e15 / collision_frequency;
  RandomNumberGenerator generator;
  relaxer.performCollisions(dt, generator, relaxed_particles, particle_operations, nullptr, nullptr);

  ASSERT_EQ(unrelaxed_particles.numParticles(), relaxed_particles.numParticles());
  for (const auto [unrelaxed_particle, relaxed_particle] : std::views::zip(unrelaxed_particles, relaxed_particles)) {
    const double likelihood_ratio =
      euler::evaluateMaxwellian(primitive_state, relaxed_particle.velocity, default_species) /
      euler::evaluateMaxwellian(primitive_state, unrelaxed_particle.velocity, default_species);
    const double expected_value = unrelaxed_particle.particle_distribution_function_value * likelihood_ratio;
    EXPECT_THAT(relaxed_particle.particle_distribution_function_value, DoubleNear(expected_value, 1.0e-10 * expected_value));
  }
}

TEST(BGKRelaxationOperations, LoneParticleInElementDoesNotRelax) {
  Discretization discretization(&mesh, order);
  ParticleOperations particle_operations(
    discretization,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    one_species
  );
  ParticleContainer unrelaxed_particles;
  unrelaxed_particles.addParticle(Particle{.velocity=mfem::Vector{100, 200, 300}, .element=0, .species=default_species, .weight=1.0});

  ParticleContainer relaxed_particles = unrelaxed_particles;
  constexpr double collision_frequency = 1.0;
  BGKRelaxationOperations relaxer(collision_frequency, default_species);
  constexpr double dt = 1.0e15 / collision_frequency;
  RandomNumberGenerator generator;
  relaxer.performCollisions(dt, generator, relaxed_particles, particle_operations, nullptr, nullptr);

  const Particle& unrelaxed_lone_particle = *unrelaxed_particles.begin();
  const Particle& relaxed_lone_particle = *relaxed_particles.begin();
  for (int idim = 0; idim < 3; idim++) {
    EXPECT_THAT(relaxed_lone_particle.velocity[idim], DoubleEq(unrelaxed_lone_particle.velocity[idim]));
  }
}

double totalKineticEnergy(const ParticleContainer& particles) {
  double total = 0.0;
  for (const Particle& particle : particles) {
    total += 0.5 * particle.weight * particle.species.mass * (particle.velocity * particle.velocity);
  }
  return total;
}

TEST(BGKRelaxationOperations, KineticEnergyIsConservedOnAverageWithFewParticlesPerElement) {
  Discretization discretization(&mesh, order);
  ParticleOperations particle_operations(
    discretization,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    one_species
  );

  ParticleContainer unrelaxed_particles;
  constexpr int num_particles = 8;
  for (int iparticle = 0; iparticle < num_particles; iparticle++) {
    unrelaxed_particles.addParticle(Particle{
      .velocity=mfem::Vector{100.0 * iparticle, -200.0 * (iparticle % 3), 50.0 * (iparticle % 5)},
      .element=iparticle % num_elems,
      .species=default_species,
      .weight=1.0 + 0.5 * (iparticle % 3)});
  }
  const double unrelaxed_energy = totalKineticEnergy(unrelaxed_particles);
  const ParticleMoments moments = particle_operations.getParticleMoments(unrelaxed_particles);
  double thermal_energy = 0.0;
  for (int element = 0; element < num_elems; element++) {
    const double element_weight = moments.number_density.at(default_species)(element) * mesh.GetElementVolume(element);
    thermal_energy += 1.5 * element_weight * constants::boltzmann_constant * moments.plug_in_temperature.at(default_species)(element);
  }

  constexpr double collision_frequency = 1.0;
  BGKRelaxationOperations relaxer(collision_frequency, default_species);
  constexpr double dt = 1.0e15 / collision_frequency;
  constexpr int num_trials = 20000;
  double mean_energy_change = 0.0;
  for (int trial = 0; trial < num_trials; trial++) {
    ParticleContainer relaxed_particles = unrelaxed_particles;
    RandomNumberGenerator generator(trial);
    relaxer.performCollisions(dt, generator, relaxed_particles, particle_operations, nullptr, nullptr);
    mean_energy_change += (totalKineticEnergy(relaxed_particles) - unrelaxed_energy) / num_trials;
  }
  EXPECT_NEAR(mean_energy_change / thermal_energy, 0.0, 0.02);
}

mfem::Vector primitiveState(const ParticleMoments& moments, double number_density, int element) {
  return mfem::Vector {
    number_density,
    moments.bulk_velocity.at(default_species)(0, element),
    moments.bulk_velocity.at(default_species)(1, element),
    moments.bulk_velocity.at(default_species)(2, element),
    moments.plug_in_temperature.at(default_species)(element)};
}

TEST(BGKRelaxationOperations, SmoothedWeightWithOneBinIsReset) {
  Discretization discretization(&mesh, order);
  ParticleOperations particle_operations(
    discretization,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    one_species
  );
  ParticleContainer unrelaxed_particles;
  for (int iparticle = 0; iparticle < 40; iparticle++) {
    unrelaxed_particles.addParticle(Particle{
      .velocity=mfem::Vector{10.0 * iparticle, -20.0 * (iparticle % 7), 5.0 * (iparticle % 3)},
      .element=iparticle % num_elems,
      .species=default_species,
      .weight=1.0 + 0.5 * (iparticle % 3),
      .particle_distribution_function_value=1.0 + 0.1 * (iparticle % 5)});
  }

  constexpr double collision_frequency = 1.0;
  constexpr double dt = 1.0 / collision_frequency;
  constexpr int smoother_bins = 1;
  ParticleContainer reset_particles = unrelaxed_particles;
  RandomNumberGenerator reset_generator(7);
  BGKRelaxationOperations(collision_frequency, default_species, BGKRelaxationOperations::DistributionFunctionUpdate::Reset)
    .performCollisions(dt, reset_generator, reset_particles, particle_operations, nullptr, nullptr);
  ParticleContainer smoothed_particles = unrelaxed_particles;
  RandomNumberGenerator smoothed_generator(7);
  BGKRelaxationOperations(collision_frequency, default_species,
    BGKRelaxationOperations::DistributionFunctionUpdate::SmoothedWeight, smoother_bins)
    .performCollisions(dt, smoothed_generator, smoothed_particles, particle_operations, nullptr, nullptr);

  ASSERT_EQ(reset_particles.numParticles(), smoothed_particles.numParticles());
  for (const auto [reset_particle, smoothed_particle] : std::views::zip(reset_particles, smoothed_particles)) {
    EXPECT_DOUBLE_EQ(smoothed_particle.velocity(0), reset_particle.velocity(0));
    EXPECT_DOUBLE_EQ(smoothed_particle.particle_distribution_function_value, reset_particle.particle_distribution_function_value);
  }
}

} // namespace
