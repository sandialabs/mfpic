#include <libmfpic/Constants.hpp>
#include <libmfpic/IsotropicElasticProcess.hpp>

#include <gtest/gtest.h>

#include <cmath>

namespace {

using namespace mfpic;

const Species electron{.charge = -constants::elementary_charge, .mass = constants::electron_mass, .name = "electron"};
const Species helium{.charge = 0.0, .mass = 6.67e-27, .name = "helium"};

double kineticEnergy(const CollisionParticle& particle) {
  return 0.5 * particle.species.mass * (particle.velocity * particle.velocity);
}

mfem::Vector momentum(const CollisionParticle& first, const CollisionParticle& second) {
  mfem::Vector total_momentum(3);
  add(first.species.mass, first.velocity, second.species.mass, second.velocity, total_momentum);
  return total_momentum;
}

class IsotropicElasticProcessWithSpecies : public testing::TestWithParam<std::pair<Species, Species>> {};

TEST_P(IsotropicElasticProcessWithSpecies, ConservesMomentumAndKineticEnergy) {
  const auto [first_species, second_species] = GetParam();
  const IsotropicElasticProcess process;
  RandomNumberGenerator generator;

  for (int i = 0; i < 100; ++i) {
    CollisionParticle first{first_species, mfem::Vector({1.0e5 + i, -2.0e4, 3.0e3})};
    CollisionParticle second{second_species, mfem::Vector({-1.0e3, 5.0e2, 2.0e3 * i})};
    const mfem::Vector momentum_before = momentum(first, second);
    const double energy_before = kineticEnergy(first) + kineticEnergy(second);

    process.scatter(first, second, generator);

    const mfem::Vector momentum_after = momentum(first, second);
    const double energy_after = kineticEnergy(first) + kineticEnergy(second);
    for (int dimension = 0; dimension < 3; ++dimension) {
      EXPECT_NEAR(momentum_after[dimension], momentum_before[dimension], 1.0e-12 * momentum_before.Norml2());
    }
    EXPECT_NEAR(energy_after, energy_before, 1.0e-12 * energy_before);
  }
}

TEST_P(IsotropicElasticProcessWithSpecies, PreservesRelativeSpeed) {
  const auto [first_species, second_species] = GetParam();
  const IsotropicElasticProcess process;
  RandomNumberGenerator generator;
  CollisionParticle first{first_species, mfem::Vector({1.0e5, -2.0e4, 3.0e3})};
  CollisionParticle second{second_species, mfem::Vector({-1.0e3, 5.0e2, 2.0e3})};
  const double relative_speed_before = first.velocity.DistanceTo(second.velocity);

  process.scatter(first, second, generator);

  EXPECT_NEAR(first.velocity.DistanceTo(second.velocity), relative_speed_before, 1.0e-12 * relative_speed_before);
}

INSTANTIATE_TEST_SUITE_P(IsotropicElasticProcess, IsotropicElasticProcessWithSpecies, testing::Values(
  std::make_pair(helium, helium),
  std::make_pair(electron, helium),
  std::make_pair(helium, electron)
));

TEST(IsotropicElasticProcess, ScattersRelativeVelocityIsotropically) {
  const IsotropicElasticProcess process;
  RandomNumberGenerator generator;
  constexpr int num_samples = 100000;
  const mfem::Vector initial_relative_direction({0.0, 0.0, 1.0});

  mfem::Vector mean_direction(3);
  mean_direction = 0.0;
  mfem::Vector mean_squared_direction(3);
  mean_squared_direction = 0.0;
  for (int i = 0; i < num_samples; ++i) {
    CollisionParticle first{helium, initial_relative_direction};
    CollisionParticle second{helium, mfem::Vector({0.0, 0.0, 0.0})};
    process.scatter(first, second, generator);

    mfem::Vector direction(3);
    subtract(first.velocity, second.velocity, direction);
    for (int dimension = 0; dimension < 3; ++dimension) {
      mean_direction[dimension] += direction[dimension] / num_samples;
      mean_squared_direction[dimension] += direction[dimension] * direction[dimension] / num_samples;
    }
  }

  for (int dimension = 0; dimension < 3; ++dimension) {
    EXPECT_NEAR(mean_direction[dimension], 0.0, 0.01);
    EXPECT_NEAR(mean_squared_direction[dimension], 1.0 / 3.0, 0.01);
  }
}

TEST(IsotropicElasticProcess, LeavesPairAtRestInCenterOfMassFrameUnchanged) {
  const IsotropicElasticProcess process;
  RandomNumberGenerator generator;
  const mfem::Vector common_velocity({1.0e3, -2.0e3, 3.0e3});
  CollisionParticle first{electron, common_velocity};
  CollisionParticle second{helium, common_velocity};

  process.scatter(first, second, generator);

  for (int dimension = 0; dimension < 3; ++dimension) {
    EXPECT_NEAR(first.velocity[dimension], common_velocity[dimension], 1.0e-12 * common_velocity.Norml2());
    EXPECT_NEAR(second.velocity[dimension], common_velocity[dimension], 1.0e-12 * common_velocity.Norml2());
  }
}

TEST(IsotropicElasticProcess, LightParticleOnHeavyParticleAtRestBarelyChangesSpeed) {
  const IsotropicElasticProcess process;
  RandomNumberGenerator generator;
  const double initial_speed = 1.0e6;
  const double max_fractional_energy_loss = 4.0 * electron.mass * helium.mass / std::pow(electron.mass + helium.mass, 2);

  for (int i = 0; i < 1000; ++i) {
    CollisionParticle scattered_electron{electron, mfem::Vector({initial_speed, 0.0, 0.0})};
    CollisionParticle helium_at_rest{helium, mfem::Vector({0.0, 0.0, 0.0})};
    process.scatter(scattered_electron, helium_at_rest, generator);

    const double fractional_energy_loss = 1.0 - std::pow(scattered_electron.velocity.Norml2() / initial_speed, 2);
    EXPECT_GE(fractional_energy_loss, -1.0e-12);
    EXPECT_LE(fractional_energy_loss, max_fractional_energy_loss * (1.0 + 1.0e-9));
  }
}

TEST(IsotropicElasticProcess, CreatesNoParticles) {
  const IsotropicElasticProcess process;
  RandomNumberGenerator generator;
  CollisionParticle first{electron, mfem::Vector({1.0e5, 0.0, 0.0})};
  CollisionParticle second{helium, mfem::Vector({0.0, 0.0, 0.0})};

  const std::vector<CollisionParticle> products = process.scatter(first, second, generator);

  EXPECT_TRUE(products.empty());
}

} // namespace
