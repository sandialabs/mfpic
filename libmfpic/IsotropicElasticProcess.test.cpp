#include <libmfpic/Constants.hpp>
#include <libmfpic/IsotropicElasticProcess.hpp>

#include <gtest/gtest.h>

#include <cmath>

namespace {

using namespace mfpic;

constexpr double electron_mass = constants::electron_mass;
constexpr double helium_mass = 6.67e-27;

double kineticEnergy(double mass, const mfem::Vector& velocity) {
  return 0.5 * mass * (velocity * velocity);
}

mfem::Vector momentum(double first_mass, const mfem::Vector& first_velocity, double second_mass, const mfem::Vector& second_velocity) {
  mfem::Vector total_momentum(3);
  add(first_mass, first_velocity, second_mass, second_velocity, total_momentum);
  return total_momentum;
}

class IsotropicElasticProcessWithMasses : public testing::TestWithParam<std::pair<double, double>> {};

TEST_P(IsotropicElasticProcessWithMasses, ConservesMomentumAndKineticEnergy) {
  const auto [first_mass, second_mass] = GetParam();
  const IsotropicElasticProcess process;
  RandomNumberGenerator generator;

  for (int i = 0; i < 100; ++i) {
    mfem::Vector first_velocity({1.0e5 + i, -2.0e4, 3.0e3});
    mfem::Vector second_velocity({-1.0e3, 5.0e2, 2.0e3 * i});
    const mfem::Vector momentum_before = momentum(first_mass, first_velocity, second_mass, second_velocity);
    const double energy_before = kineticEnergy(first_mass, first_velocity) + kineticEnergy(second_mass, second_velocity);

    process.scatter({first_velocity, first_mass}, {second_velocity, second_mass}, generator);

    const mfem::Vector momentum_after = momentum(first_mass, first_velocity, second_mass, second_velocity);
    const double energy_after = kineticEnergy(first_mass, first_velocity) + kineticEnergy(second_mass, second_velocity);
    for (int dimension = 0; dimension < 3; ++dimension) {
      EXPECT_NEAR(momentum_after[dimension], momentum_before[dimension], 1.0e-12 * momentum_before.Norml2());
    }
    EXPECT_NEAR(energy_after, energy_before, 1.0e-12 * energy_before);
  }
}

TEST_P(IsotropicElasticProcessWithMasses, PreservesRelativeSpeed) {
  const auto [first_mass, second_mass] = GetParam();
  const IsotropicElasticProcess process;
  RandomNumberGenerator generator;
  mfem::Vector first_velocity({1.0e5, -2.0e4, 3.0e3});
  mfem::Vector second_velocity({-1.0e3, 5.0e2, 2.0e3});
  const double relative_speed_before = first_velocity.DistanceTo(second_velocity);

  process.scatter({first_velocity, first_mass}, {second_velocity, second_mass}, generator);

  EXPECT_NEAR(first_velocity.DistanceTo(second_velocity), relative_speed_before, 1.0e-12 * relative_speed_before);
}

INSTANTIATE_TEST_SUITE_P(IsotropicElasticProcess, IsotropicElasticProcessWithMasses, testing::Values(
  std::make_pair(helium_mass, helium_mass),
  std::make_pair(electron_mass, helium_mass),
  std::make_pair(helium_mass, electron_mass)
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
    mfem::Vector first_velocity = initial_relative_direction;
    mfem::Vector second_velocity({0.0, 0.0, 0.0});
    process.scatter({first_velocity, helium_mass}, {second_velocity, helium_mass}, generator);

    mfem::Vector direction(3);
    subtract(first_velocity, second_velocity, direction);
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
  mfem::Vector first_velocity = common_velocity;
  mfem::Vector second_velocity = common_velocity;

  process.scatter({first_velocity, electron_mass}, {second_velocity, helium_mass}, generator);

  for (int dimension = 0; dimension < 3; ++dimension) {
    EXPECT_NEAR(first_velocity[dimension], common_velocity[dimension], 1.0e-12 * common_velocity.Norml2());
    EXPECT_NEAR(second_velocity[dimension], common_velocity[dimension], 1.0e-12 * common_velocity.Norml2());
  }
}

TEST(IsotropicElasticProcess, LightParticleOnHeavyParticleAtRestBarelyChangesSpeed) {
  const IsotropicElasticProcess process;
  RandomNumberGenerator generator;
  const double initial_speed = 1.0e6;
  const double max_fractional_energy_loss = 4.0 * electron_mass * helium_mass / std::pow(electron_mass + helium_mass, 2);

  for (int i = 0; i < 1000; ++i) {
    mfem::Vector electron_velocity({initial_speed, 0.0, 0.0});
    mfem::Vector helium_velocity({0.0, 0.0, 0.0});
    process.scatter({electron_velocity, electron_mass}, {helium_velocity, helium_mass}, generator);

    const double fractional_energy_loss = 1.0 - std::pow(electron_velocity.Norml2() / initial_speed, 2);
    EXPECT_GE(fractional_energy_loss, -1.0e-12);
    EXPECT_LE(fractional_energy_loss, max_fractional_energy_loss * (1.0 + 1.0e-9));
  }
}

TEST(IsotropicElasticProcess, CreatesNoParticles) {
  const IsotropicElasticProcess process;
  RandomNumberGenerator generator;
  mfem::Vector first_velocity({1.0e5, 0.0, 0.0});
  mfem::Vector second_velocity({0.0, 0.0, 0.0});

  const std::vector<CollisionProduct> products =
    process.scatter({first_velocity, electron_mass}, {second_velocity, helium_mass}, generator);

  EXPECT_TRUE(products.empty());
}

} // namespace
