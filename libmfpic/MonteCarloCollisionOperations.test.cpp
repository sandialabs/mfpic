#include <libmfpic/Constants.hpp>
#include <libmfpic/Euler.hpp>
#include <libmfpic/IsotropicElasticProcess.hpp>
#include <libmfpic/MonteCarloCollisionOperations.hpp>
#include <libmfpic/ParticleContainer.hpp>
#include <libmfpic/ParticleOperations.hpp>
#include <libmfpic/ReflectingParticleBoundary.hpp>
#include <libmfpic/TabulatedCrossSection.hpp>

#include <gtest/gtest.h>

#include <cmath>

namespace {

using namespace mfpic;

constexpr double helium_mass = 6.67e-27;
const Species ion{.charge = constants::elementary_charge, .mass = helium_mass, .name = "ion"};
const Species electron{.charge = -constants::elementary_charge, .mass = constants::electron_mass, .name = "electron"};
const std::unordered_map<std::string, Species> species_map{{"ion", ion}, {"electron", electron}};

constexpr double gas_number_density = 1.0e20;
constexpr double constant_cross_section = 1.0e-19;

BackgroundGas makeGas(double temperature) {
  return BackgroundGas{
    .species = Species{.charge = 0.0, .mass = helium_mass, .name = "background gas"},
    .number_density = gas_number_density,
    .temperature = temperature,
  };
}

std::shared_ptr<const CrossSection> makeConstantCrossSection() {
  return std::make_shared<TabulatedCrossSection>(std::vector<double>{0.0}, std::vector<double>{constant_cross_section});
}

MonteCarloCollisionOperations makeElasticOperations(double gas_temperature) {
  return MonteCarloCollisionOperations(ion, makeGas(gas_temperature), {
    CollisionChannel{.cross_section = makeConstantCrossSection(), .process = std::make_shared<IsotropicElasticProcess>()},
  });
}

class MonteCarloCollisionOperationsTest : public testing::Test {
protected:
  static constexpr int num_mesh_elems = 2;
  static constexpr double domain_length = 1.0;
  static constexpr int basis_order = 1;

  MonteCarloCollisionOperationsTest()
  : mesh_(mfem::Mesh::MakeCartesian1D(num_mesh_elems, domain_length)),
    discretization_(&mesh_, basis_order),
    particle_operations_(discretization_, {}, std::make_shared<ReflectingParticleBoundaryFactory>(), species_map)
  {}

  static Particle makeParticle(const Species& species, const mfem::Vector& velocity, int element = 0) {
    return Particle{
      .position = mfem::Vector({element == 0 ? 0.25 : 0.75, 0.0, 0.0}),
      .velocity = velocity,
      .element = element,
      .species = species,
      .weight = 1.0,
    };
  }

  static int countChangedVelocities(const ParticleContainer& before, const ParticleContainer& after, int first, int last) {
    int num_changed = 0;
    for (int i = first; i < last; ++i) {
      const mfem::Vector& old_velocity = std::next(before.begin(), i)->velocity;
      const mfem::Vector& new_velocity = std::next(after.begin(), i)->velocity;
      num_changed += old_velocity.DistanceTo(new_velocity) > 0.0;
    }
    return num_changed;
  }

  mfem::Mesh mesh_;
  Discretization discretization_;
  ParticleOperations particle_operations_;
  RandomNumberGenerator generator_;
};

TEST_F(MonteCarloCollisionOperationsTest, CollidedFractionMatchesNullCollisionProbabilities) {
  constexpr double fast_speed = 2.0e4;
  constexpr double slow_speed = 5.0e3;
  constexpr double dt = 5.0e-7;
  constexpr int num_per_group = 100000;
  ParticleContainer particles;
  for (int i = 0; i < num_per_group; ++i) particles.addParticle(makeParticle(ion, mfem::Vector({fast_speed, 0.0, 0.0})));
  for (int i = 0; i < num_per_group; ++i) particles.addParticle(makeParticle(ion, mfem::Vector({slow_speed, 0.0, 0.0})));
  const ParticleContainer particles_before = particles;

  constexpr double background_temperature = 0.0;
  makeElasticOperations(background_temperature).performCollisions(
    dt,
    generator_,
    particles,
    particle_operations_,
    nullptr,
    nullptr
  );

  const double majorant_frequency = gas_number_density * constant_cross_section * fast_speed;
  const double candidate_probability = -std::expm1(-majorant_frequency * dt);
  for (const auto& [first, speed] : {std::pair{0, fast_speed}, std::pair{num_per_group, slow_speed}}) {
    const double expected_fraction = candidate_probability * gas_number_density * constant_cross_section * speed / majorant_frequency;
    const double fraction = static_cast<double>(countChangedVelocities(particles_before, particles, first, first + num_per_group)) / num_per_group;
    const double standard_error = std::sqrt(expected_fraction * (1.0 - expected_fraction) / num_per_group);
    EXPECT_NEAR(fraction, expected_fraction, 5.0 * standard_error) << "for speed " << speed;
  }
}

TEST_F(MonteCarloCollisionOperationsTest, ElasticCollisionsThermalizeIonsToGasTemperature) {
  constexpr double gas_temperature = 300.0;
  constexpr int num_particles = 20000;
  ParticleContainer particles;
  for (int i = 0; i < num_particles; ++i) particles.addParticle(makeParticle(ion, mfem::Vector({3.0e3, 0.0, 0.0})));
  const MonteCarloCollisionOperations operations = makeElasticOperations(gas_temperature);

  constexpr double dt = 3.0e-6;
  for (int step = 0; step < 300; ++step) {
    operations.performCollisions(dt, generator_, particles, particle_operations_, nullptr, nullptr);
  }

  mfem::Vector mean_velocity(3);
  mean_velocity = 0.0;
  for (const Particle& particle : particles) mean_velocity.Add(1.0 / num_particles, particle.velocity);
  double mean_squared_peculiar_speed = 0.0;
  for (const Particle& particle : particles) {
    mean_squared_peculiar_speed += particle.velocity.DistanceSquaredTo(mean_velocity) / num_particles;
  }
  const double temperature = helium_mass * mean_squared_peculiar_speed / (3.0 * constants::boltzmann_constant);
  const double gas_thermal_speed = std::sqrt(constants::boltzmann_constant * gas_temperature / helium_mass);

  EXPECT_LT(mean_velocity.Norml2(), 0.05 * gas_thermal_speed);
  EXPECT_NEAR(temperature, gas_temperature, 0.03 * gas_temperature);
}

class CreatesElectron : public CollisionProcess {
public:
  std::vector<CollisionParticle> scatter(CollisionParticle&, CollisionParticle&, RandomNumberGenerator&) const override {
    return {CollisionParticle{.species = electron, .velocity = mfem::Vector({1.0e6, 2.0e5, -3.0e5})}};
  }
};

TEST_F(MonteCarloCollisionOperationsTest, AddsCreatedParticlesAtCollidingParticle) {
  ParticleContainer particles;
  constexpr int num_ions = 5000;
  for (int i = 0; i < num_ions; ++i) {
    Particle particle = makeParticle(ion, mfem::Vector({1.0e4, 50.0 * (i % 5), 0.0}), i % 2);
    particle.weight = 2.0 + i % 3;
    particles.addParticle(particle);
  }
  constexpr double gas_temperature = 300.0;
  const MonteCarloCollisionOperations operations(ion, makeGas(gas_temperature), {
    CollisionChannel{.cross_section = makeConstantCrossSection(), .process = std::make_shared<CreatesElectron>()},
  });
  const ParticleMoments moments_before = particle_operations_.getParticleMoments(particles);

  operations.performCollisions(1.0e-6, generator_, particles, particle_operations_, nullptr, nullptr);

  const int num_created = particles.numParticles() - num_ions;
  EXPECT_GT(num_created, 0);
  for (int i = num_ions; i < particles.numParticles(); ++i) {
    const Particle& created = *std::next(particles.begin(), i);
    EXPECT_EQ(created.species, electron);
    EXPECT_EQ(created.position(0), created.element == 0 ? 0.25 : 0.75);
  }
}

class IonizesPartner : public CollisionProcess {
public:
  std::vector<CollisionParticle> scatter(CollisionParticle&, CollisionParticle& second, RandomNumberGenerator&) const override {
    second.species = ion;
    return {CollisionParticle{.species = electron, .velocity = mfem::Vector({1.0e6, 2.0e5, -3.0e5})}};
  }
};

TEST_F(MonteCarloCollisionOperationsTest, PartnerWhoseSpeciesChangedIsCreated) {
  ParticleContainer particles;
  constexpr int num_electrons = 5000;
  for (int i = 0; i < num_electrons; ++i) particles.addParticle(makeParticle(electron, mfem::Vector({1.0e6, 0.0, 0.0})));
  constexpr double gas_temperature = 300.0;
  const MonteCarloCollisionOperations operations(electron, makeGas(gas_temperature), {
    CollisionChannel{.cross_section = makeConstantCrossSection(), .process = std::make_shared<IonizesPartner>()},
  });

  constexpr double dt = 1.0e-9;
  operations.performCollisions(dt, generator_, particles, particle_operations_, nullptr, nullptr);

  int num_created_electrons = 0;
  int num_created_ions = 0;
  for (int i = num_electrons; i < particles.numParticles(); ++i) {
    const Particle& created = *(particles.begin() + i);
    if (created.species == ion) {
      ++num_created_ions;
    } else {
      ++num_created_electrons;
      EXPECT_EQ(created.species, electron);
    }
  }
  EXPECT_GT(num_created_ions, 0);
  EXPECT_EQ(num_created_ions, num_created_electrons);
}

TEST_F(MonteCarloCollisionOperationsTest, UnchangedPartnerIsNotCreated) {
  ParticleContainer particles;
  constexpr int num_ions = 5000;
  for (int i = 0; i < num_ions; ++i) particles.addParticle(makeParticle(ion, mfem::Vector({1.0e4, 0.0, 0.0})));

  constexpr double gas_temperature = 300.0;
  constexpr double dt = 1.0e-6;
  makeElasticOperations(gas_temperature).performCollisions(dt, generator_, particles, particle_operations_, nullptr, nullptr);

  EXPECT_EQ(particles.numParticles(), num_ions);
}

TEST_F(MonteCarloCollisionOperationsTest, OnlyProjectileSpeciesCollides) {
  ParticleContainer particles;
  constexpr int num_particles_per_group = 1000;
  for (int i = 0; i < num_particles_per_group; ++i) particles.addParticle(makeParticle(electron, mfem::Vector({1.0e6, 0.0, 0.0})));
  for (int i = 0; i < num_particles_per_group; ++i) particles.addParticle(makeParticle(ion, mfem::Vector({1.0e4, 0.0, 0.0})));
  const ParticleContainer particles_before = particles;

  constexpr double gas_temperature = 300.0;
  constexpr double dt = 1.0e-5;
  makeElasticOperations(gas_temperature).performCollisions(dt, generator_, particles, particle_operations_, nullptr, nullptr);

  EXPECT_EQ(countChangedVelocities(particles_before, particles, 0, num_particles_per_group), 0);
  EXPECT_GT(countChangedVelocities(particles_before, particles, num_particles_per_group, 2*num_particles_per_group), 0);
}

TEST(MonteCarloCollisionOperations, RequiresThreeVelocityDimensions) {
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian1D(2, 1.0);
  Discretization discretization(&mesh, 1);
  constexpr int velocity_dims = 1;
  ParticleOperations particle_operations(
    discretization, {}, std::make_shared<ReflectingParticleBoundaryFactory>(), species_map, velocity_dims);
  ParticleContainer particles;
  RandomNumberGenerator generator;

  constexpr double gas_temperature = 300.0;
  constexpr double dt = 1.0e-6;
  EXPECT_THROW(
    makeElasticOperations(gas_temperature).performCollisions(dt, generator, particles, particle_operations, nullptr, nullptr),
    std::logic_error);
}

} // namespace
