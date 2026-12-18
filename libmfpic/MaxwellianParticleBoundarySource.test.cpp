#include <libmfpic/AbsorbingParticleBoundary.hpp>
#include <libmfpic/Constants.hpp>
#include <libmfpic/Discretization.hpp>
#include <libmfpic/MaxwellianParticleBoundarySource.hpp>
#include <libmfpic/ReflectingParticleBoundary.hpp>

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <string>

namespace {

using namespace mfpic;

const Species proton_species{.charge = constants::elementary_charge, .mass = constants::proton_mass, .name = "proton"};
const std::unordered_map<std::string, Species> species_map{{"proton", proton_species}};
const std::vector<std::shared_ptr<ParticleBoundaryFactory>> no_particle_boundary_factories;

constexpr double flux_density = 1.0e20;
constexpr double temperature = 11600.0;
constexpr int left_boundary_attribute_1d = 1;
const mfem::Vector zero_bulk_velocity({0.0, 0.0, 0.0});

struct BoundarySourceTestSetup {
  std::shared_ptr<mfem::Mesh> mesh;
  Discretization discretization;
  ParticleOperations particle_operations;

  BoundarySourceTestSetup(
    std::shared_ptr<mfem::Mesh> mesh_in,
    std::shared_ptr<ParticleBoundaryFactory> default_particle_boundary_factory)
    : mesh(mesh_in)
    , discretization(mesh.get(), 1)
    , particle_operations(discretization, no_particle_boundary_factories, default_particle_boundary_factory, species_map, 3)
  {}
};

double thermalSpeed() {
  return std::sqrt(constants::boltzmann_constant * temperature / proton_species.mass);
}

TEST(MaxwellianParticleBoundarySource, CreatesRequestedNumberOfParticlesWithFluxWeight) {
  constexpr double domain_length = 1.0;
  constexpr int num_elements = 10;
  BoundarySourceTestSetup setup(
    std::make_shared<mfem::Mesh>(mfem::Mesh::MakeCartesian1D(num_elements, domain_length)),
    std::make_shared<ReflectingParticleBoundaryFactory>());
  constexpr int num_particles = 50;
  MaxwellianParticleBoundarySource source(
    setup.mesh, left_boundary_attribute_1d, proton_species, num_particles, flux_density, temperature, zero_bulk_velocity, 3);
  RandomNumberGenerator generator;
  const double dt = 1.0e-3 * domain_length / thermalSpeed();

  const ParticleContainer particles = source.loadParticles(generator, setup.particle_operations, dt);

  ASSERT_EQ(particles.numParticles(), num_particles);
  const double expected_weight = flux_density * 1.0 * dt / num_particles;
  for (const Particle& particle : particles) {
    EXPECT_DOUBLE_EQ(particle.weight, expected_weight);
    EXPECT_EQ(particle.species, proton_species);
    EXPECT_TRUE(particle.is_alive);
    EXPECT_GT(particle.particle_distribution_function_value, 0.0);
  }
}

TEST(MaxwellianParticleBoundarySource, ParticlesArePushedInwardByLessThanOneTimestep) {
  constexpr double domain_length = 1.0;
  constexpr int num_elements = 10;
  BoundarySourceTestSetup setup(
    std::make_shared<mfem::Mesh>(mfem::Mesh::MakeCartesian1D(num_elements, domain_length)),
    std::make_shared<ReflectingParticleBoundaryFactory>());
  constexpr int num_particles = 500;
  MaxwellianParticleBoundarySource source(
    setup.mesh, left_boundary_attribute_1d, proton_species, num_particles, flux_density, temperature, zero_bulk_velocity, 3);
  RandomNumberGenerator generator;
  const double dt = 0.05 * domain_length / thermalSpeed();

  const ParticleContainer particles = source.loadParticles(generator, setup.particle_operations, dt);

  int num_particles_strictly_inside = 0;
  for (const Particle& particle : particles) {
    EXPECT_GT(particle.velocity[0], 0.0);
    EXPECT_GE(particle.position[0], 0.0);
    EXPECT_LE(particle.position[0], particle.velocity[0] * dt);
    const double element_width = domain_length / num_elements;
    EXPECT_EQ(particle.element, std::min(static_cast<int>(particle.position[0] / element_width), num_elements - 1));
    if (particle.position[0] > 0.0) num_particles_strictly_inside++;
  }
  EXPECT_EQ(num_particles_strictly_inside, num_particles);
}

TEST(MaxwellianParticleBoundarySource, ParticlesCrossingAbsorbingBoundaryDuringPartialPushAreRemoved) {
  constexpr double domain_length = 1.0;
  constexpr int num_elements = 4;
  BoundarySourceTestSetup setup(
    std::make_shared<mfem::Mesh>(mfem::Mesh::MakeCartesian1D(num_elements, domain_length)),
    std::make_shared<AbsorbingParticleBoundaryFactory>());
  constexpr int num_particles = 1000;
  MaxwellianParticleBoundarySource source(
    setup.mesh, left_boundary_attribute_1d, proton_species, num_particles, flux_density, temperature, zero_bulk_velocity, 3);
  RandomNumberGenerator generator;
  const double dt = 2.0 * domain_length / thermalSpeed();

  const ParticleContainer particles = source.loadParticles(generator, setup.particle_operations, dt);

  EXPECT_LT(particles.numParticles(), num_particles);
  EXPECT_GT(particles.numParticles(), 0);
  for (const Particle& particle : particles) {
    EXPECT_TRUE(particle.is_alive);
    EXPECT_LT(particle.position[0], domain_length);
  }
}

TEST(MaxwellianParticleBoundarySource, ParticlesEnter2DDomainThroughTopSide) {
  constexpr int num_elements_per_side = 4;
  std::shared_ptr<mfem::Mesh> mesh = std::make_shared<mfem::Mesh>(
    mfem::Mesh::MakeCartesian2D(num_elements_per_side, num_elements_per_side, mfem::Element::TRIANGLE));
  constexpr int top_boundary_attribute_2d = 3;
  BoundarySourceTestSetup setup(mesh, std::make_shared<ReflectingParticleBoundaryFactory>());
  constexpr int num_particles = 300;
  MaxwellianParticleBoundarySource source(
    setup.mesh, top_boundary_attribute_2d, proton_species, num_particles, flux_density, temperature, zero_bulk_velocity, 3);
  RandomNumberGenerator generator;
  const double dt = 0.02 / thermalSpeed();

  const ParticleContainer particles = source.loadParticles(generator, setup.particle_operations, dt);

  ASSERT_EQ(particles.numParticles(), num_particles);
  for (const Particle& particle : particles) {
    EXPECT_LT(particle.velocity[1], 0.0);
    EXPECT_LE(particle.position[1], 1.0);
    EXPECT_GE(particle.position[1], 1.0 + particle.velocity[1] * dt * (1.0 + 1.0e-12));
  }
}

TEST(MaxwellianParticleBoundarySource, ThrowsIfBoundaryAttributeHasNoFaces) {
  const auto mesh = std::make_shared<mfem::Mesh>(mfem::Mesh::MakeCartesian1D(4, 1.0));
  constexpr int nonexistent_boundary_attribute = 7;

  EXPECT_THROW(
    MaxwellianParticleBoundarySource(mesh, nonexistent_boundary_attribute, proton_species, 1, flux_density, temperature, zero_bulk_velocity, 3),
    std::logic_error);
}

TEST(MaxwellianParticleBoundarySource, GetBulkVelocityReturnsConstructorArgument) {
  const auto mesh = std::make_shared<mfem::Mesh>(mfem::Mesh::MakeCartesian1D(4, 1.0));
  const mfem::Vector bulk_velocity({1.0e4, -2.0e3, 3.0e2});
  const MaxwellianParticleBoundarySource source(
    mesh, left_boundary_attribute_1d, proton_species, 1, flux_density, temperature, bulk_velocity, 3);

  ASSERT_EQ(source.getBulkVelocity().Size(), 3);
  for (int dimension = 0; dimension < 3; dimension++) {
    EXPECT_DOUBLE_EQ(source.getBulkVelocity()[dimension], bulk_velocity[dimension]);
  }
}

TEST(MaxwellianParticleBoundarySource, InjectedNormalVelocitiesFollowNormalDrift) {
  constexpr double domain_length = 1.0;
  constexpr int num_elements = 10;
  BoundarySourceTestSetup setup(
    std::make_shared<mfem::Mesh>(mfem::Mesh::MakeCartesian1D(num_elements, domain_length)),
    std::make_shared<ReflectingParticleBoundaryFactory>());
  constexpr int num_particles = 20000;
  constexpr double normal_speed_ratio = 3.0;
  const mfem::Vector bulk_velocity({normal_speed_ratio * thermalSpeed(), 0.0, 0.0});
  MaxwellianParticleBoundarySource source(
    setup.mesh, left_boundary_attribute_1d, proton_species, num_particles, flux_density, temperature, bulk_velocity, 1);
  RandomNumberGenerator generator;
  const double dt = 1.0e-3 * domain_length / thermalSpeed();

  const ParticleContainer particles = source.loadParticles(generator, setup.particle_operations, dt);

  ASSERT_EQ(particles.numParticles(), num_particles);
  double mean_normal_speed = 0.0;
  for (const Particle& particle : particles) {
    EXPECT_GT(particle.velocity[0], 0.0);
    mean_normal_speed += particle.velocity[0] / num_particles;
  }

  // Mean of the flux-weighted normal speed, sigma (s + Phi(s) / (phi(s) + s Phi(s))), with s = u_n / sigma.
  const double standard_normal_pdf = std::exp(-0.5 * normal_speed_ratio * normal_speed_ratio) / std::sqrt(2.0 * M_PI);
  const double standard_normal_cdf = 0.5 * std::erfc(-normal_speed_ratio / std::sqrt(2.0));
  const double expected_mean_normal_speed = thermalSpeed() * (normal_speed_ratio
    + standard_normal_cdf / (standard_normal_pdf + normal_speed_ratio * standard_normal_cdf));
  constexpr double relative_tolerance = 0.01;
  EXPECT_NEAR(mean_normal_speed, expected_mean_normal_speed, relative_tolerance * expected_mean_normal_speed);
}

TEST(MaxwellianParticleBoundarySource, InjectedTangentialVelocitiesFollowTangentialDriftThrough2DTopSide) {
  constexpr int num_elements_per_side = 4;
  std::shared_ptr<mfem::Mesh> mesh = std::make_shared<mfem::Mesh>(
    mfem::Mesh::MakeCartesian2D(num_elements_per_side, num_elements_per_side, mfem::Element::TRIANGLE));
  constexpr int top_boundary_attribute_2d = 3;
  BoundarySourceTestSetup setup(mesh, std::make_shared<ReflectingParticleBoundaryFactory>());
  constexpr int num_particles = 20000;
  const mfem::Vector bulk_velocity({2.0 * thermalSpeed(), -1.0 * thermalSpeed(), 0.5 * thermalSpeed()});
  MaxwellianParticleBoundarySource source(
    setup.mesh, top_boundary_attribute_2d, proton_species, num_particles, flux_density, temperature, bulk_velocity, 3);
  RandomNumberGenerator generator;
  const double dt = 1.0e-3 / thermalSpeed();

  const ParticleContainer particles = source.loadParticles(generator, setup.particle_operations, dt);

  ASSERT_EQ(particles.numParticles(), num_particles);
  double mean_x_velocity = 0.0;
  double mean_z_velocity = 0.0;
  for (const Particle& particle : particles) {
    EXPECT_LT(particle.velocity[1], 0.0);
    mean_x_velocity += particle.velocity[0] / num_particles;
    mean_z_velocity += particle.velocity[2] / num_particles;
  }

  // The standard error of each tangential mean is sigma / sqrt(num_particles), about 0.007 sigma.
  constexpr double absolute_tolerance_in_thermal_speeds = 0.03;
  EXPECT_NEAR(mean_x_velocity, bulk_velocity[0], absolute_tolerance_in_thermal_speeds * thermalSpeed());
  EXPECT_NEAR(mean_z_velocity, bulk_velocity[2], absolute_tolerance_in_thermal_speeds * thermalSpeed());
}

struct DistributionFunctionMoments {
  double number_density;
  double inward_flux_density;
};

// Integrates the 1V distribution function over the inward velocities near the drift with the midpoint rule.
DistributionFunctionMoments integrateDistributionFunction(
  const MaxwellianParticleBoundarySource& source,
  const mfem::Vector& outward_unit_normal,
  double inward_normal_drift_speed
) {
  constexpr int num_intervals = 20000;
  constexpr double half_width_in_thermal_speeds = 12.0;
  const double min_speed = std::max(0.0, inward_normal_drift_speed - half_width_in_thermal_speeds * thermalSpeed());
  const double max_speed = std::max(0.0, inward_normal_drift_speed) + half_width_in_thermal_speeds * thermalSpeed();
  const double dv = (max_speed - min_speed) / num_intervals;

  DistributionFunctionMoments moments{.number_density = 0.0, .inward_flux_density = 0.0};
  mfem::Vector velocity(1);
  for (int i = 0; i < num_intervals; i++) {
    const double inward_normal_speed = min_speed + (i + 0.5) * dv;
    velocity[0] = -inward_normal_speed * outward_unit_normal[0];
    const double value = source.distributionFunctionValue(velocity, outward_unit_normal);
    moments.number_density += value * dv;
    moments.inward_flux_density += inward_normal_speed * value * dv;
  }
  return moments;
}

// Number density next to the boundary, n Phi(s), with n = Gamma / (sigma (phi(s) + s Phi(s))) and s = u_n / sigma.
double expectedNearWallDensity(double normal_speed_ratio) {
  const double standard_normal_pdf = std::exp(-0.5 * normal_speed_ratio * normal_speed_ratio) / std::sqrt(2.0 * M_PI);
  const double standard_normal_cdf = 0.5 * std::erfc(-normal_speed_ratio / std::sqrt(2.0));
  const double gas_number_density =
    flux_density / (thermalSpeed() * (standard_normal_pdf + normal_speed_ratio * standard_normal_cdf));
  return gas_number_density * standard_normal_cdf;
}

void testDistributionFunctionMoments(int boundary_attribute, double outward_normal_x, double normal_speed_ratio) {
  const auto mesh = std::make_shared<mfem::Mesh>(mfem::Mesh::MakeCartesian1D(4, 1.0));
  const mfem::Vector outward_unit_normal({outward_normal_x, 0.0, 0.0});
  const double inward_normal_drift_speed = normal_speed_ratio * thermalSpeed();
  const mfem::Vector bulk_velocity({-inward_normal_drift_speed * outward_normal_x, 0.0, 0.0});
  const MaxwellianParticleBoundarySource source(
    mesh, boundary_attribute, proton_species, 1, flux_density, temperature, bulk_velocity, 1);

  const DistributionFunctionMoments moments =
    integrateDistributionFunction(source, outward_unit_normal, inward_normal_drift_speed);

  constexpr double relative_tolerance = 1.0e-6;
  const double expected_near_wall_density = expectedNearWallDensity(normal_speed_ratio);
  EXPECT_NEAR(moments.number_density, expected_near_wall_density, relative_tolerance * expected_near_wall_density);
  EXPECT_NEAR(moments.inward_flux_density, flux_density, relative_tolerance * flux_density);
}

constexpr int right_boundary_attribute_1d = 2;

TEST(MaxwellianParticleBoundarySource, DistributionFunctionIntegratesToNearWallDensityAndFluxDensityWithoutDrift) {
  constexpr double zero_normal_speed_ratio = 0.0;
  testDistributionFunctionMoments(left_boundary_attribute_1d, -1.0, zero_normal_speed_ratio);
  // Without drift the near-wall density reduces to Gamma sqrt(pi / 2) / sigma.
  EXPECT_NEAR(
    expectedNearWallDensity(zero_normal_speed_ratio),
    flux_density * std::sqrt(M_PI / 2.0) / thermalSpeed(),
    1.0e-12 * flux_density / thermalSpeed());
}

TEST(MaxwellianParticleBoundarySource, DistributionFunctionIntegratesToNearWallDensityAndFluxDensityWithDrift) {
  for (const double normal_speed_ratio : {-1.0, 0.5, 3.0, 50.0}) {
    SCOPED_TRACE("normal speed ratio " + std::to_string(normal_speed_ratio));
    SCOPED_TRACE("left side");
    testDistributionFunctionMoments(left_boundary_attribute_1d, -1.0, normal_speed_ratio);
  }
}

TEST(MaxwellianParticleBoundarySource, DistributionFunctionUsesInwardDriftOnRightSide) {
  for (const double normal_speed_ratio : {-1.0, 3.0}) {
    SCOPED_TRACE("normal speed ratio " + std::to_string(normal_speed_ratio));
    testDistributionFunctionMoments(right_boundary_attribute_1d, 1.0, normal_speed_ratio);
  }
}

TEST(MaxwellianParticleBoundarySource, DistributionFunctionIsZeroForVelocitiesLeavingTheDomain) {
  const auto mesh = std::make_shared<mfem::Mesh>(mfem::Mesh::MakeCartesian1D(4, 1.0));
  const mfem::Vector bulk_velocity({3.0 * thermalSpeed(), 0.0, 0.0});
  const MaxwellianParticleBoundarySource source(
    mesh, left_boundary_attribute_1d, proton_species, 1, flux_density, temperature, bulk_velocity, 1);
  const mfem::Vector left_outward_unit_normal({-1.0, 0.0, 0.0});

  for (const double normal_velocity : {-thermalSpeed(), 0.0}) {
    const mfem::Vector velocity({normal_velocity});
    EXPECT_EQ(source.distributionFunctionValue(velocity, left_outward_unit_normal), 0.0);
  }
  const mfem::Vector inward_velocity({thermalSpeed()});
  EXPECT_GT(source.distributionFunctionValue(inward_velocity, left_outward_unit_normal), 0.0);
}

TEST(MaxwellianParticleBoundarySource, InjectedParticlesHaveFiniteDistributionFunctionValuesForColdBeam) {
  constexpr double domain_length = 1.0;
  constexpr int num_elements = 10;
  BoundarySourceTestSetup setup(
    std::make_shared<mfem::Mesh>(mfem::Mesh::MakeCartesian1D(num_elements, domain_length)),
    std::make_shared<ReflectingParticleBoundaryFactory>());
  constexpr int num_particles = 1000;
  const mfem::Vector bulk_velocity({500.0 * thermalSpeed(), 0.0, 0.0});
  MaxwellianParticleBoundarySource source(
    setup.mesh, left_boundary_attribute_1d, proton_species, num_particles, flux_density, temperature, bulk_velocity, 3);
  RandomNumberGenerator generator;
  const double dt = 1.0e-3 * domain_length / bulk_velocity[0];

  const ParticleContainer particles = source.loadParticles(generator, setup.particle_operations, dt);

  ASSERT_EQ(particles.numParticles(), num_particles);
  for (const Particle& particle : particles) {
    EXPECT_TRUE(std::isfinite(particle.particle_distribution_function_value));
    EXPECT_GT(particle.particle_distribution_function_value, 0.0);
  }
}

} // namespace
