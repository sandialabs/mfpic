#include <libmfpic/GenerateMaxwellianVelocity.hpp>

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <string>
#include <vector>

namespace {

using namespace mfpic;

constexpr double mass = 1.0;
const mfem::Vector zero_bulk_velocity({0.0, 0.0, 0.0});

TEST(GenerateMaxwellianVelocity, GeneratedVelocityEqualsBulkVelocityWhenTemperatureIsZero) {
  const mfem::Vector bulk_velocity({1.0, 2.0, 3.0});
  constexpr double temperature = 0.0;
  RandomNumberGenerator generator;

  mfem::Vector velocity = generateMaxwellianVelocity(bulk_velocity, temperature, mass, generator);

  for (int dimension = 0; dimension < 3; dimension++) {
    EXPECT_DOUBLE_EQ(velocity[dimension], bulk_velocity[dimension]);
  }
}

TEST(GenerateMaxwellianVelocity, GeneratedVelocitiesAreMaxwellian) {
  const mfem::Vector nominal_bulk_velocity({300.0, 600.0, 1000.0});
  constexpr double temperature = 11600.0;
  constexpr int num_samples = 20000;
  RandomNumberGenerator generator;

  std::vector<mfem::Vector> generated_velocities;
  for (int i = 0; i < num_samples; i++) {
    generated_velocities.emplace_back(generateMaxwellianVelocity(nominal_bulk_velocity, temperature, mass, generator));
  }

  mfem::Vector actual_bulk_velocity({0.0, 0.0, 0.0});
  for (const mfem::Vector& generated_velocity : generated_velocities) {
    actual_bulk_velocity += generated_velocity;
  }
  actual_bulk_velocity /= num_samples;
  constexpr double relative_tolerance = 0.1;
  for (int i = 0; i < 3; i++) {
    EXPECT_NEAR(actual_bulk_velocity[i], nominal_bulk_velocity[i], relative_tolerance * nominal_bulk_velocity[i]);
  }

  double sample_variance = 0.0;
  for (const mfem::Vector& generated_velocity : generated_velocities) {
    mfem::Vector relative_velocity = generated_velocity;
    relative_velocity -= actual_bulk_velocity;
    sample_variance += relative_velocity * relative_velocity;
  }
  sample_variance /= num_samples - 1;
  constexpr double expected_sample_variance = 3.0 * constants::boltzmann_constant * temperature / mass;
  EXPECT_NEAR(sample_variance, expected_sample_variance, relative_tolerance * expected_sample_variance);
}

struct FluxVelocityStatistics {
  double min_normal_speed;
  double mean_normal_speed;
  double mean_squared_normal_speed;
  mfem::Vector mean_tangential_velocity;
  double mean_squared_tangential_speed;
};

FluxVelocityStatistics sampleFluxVelocityStatistics(
  const mfem::Vector& unit_normal,
  double temperature,
  int num_samples,
  int velocity_dims
) {
  RandomNumberGenerator generator;
  FluxVelocityStatistics statistics{
    .min_normal_speed = std::numeric_limits<double>::max(),
    .mean_normal_speed = 0.0,
    .mean_squared_normal_speed = 0.0,
    .mean_tangential_velocity = mfem::Vector({0.0, 0.0, 0.0}),
    .mean_squared_tangential_speed = 0.0,
  };
  for (int i = 0; i < num_samples; i++) {
    const mfem::Vector velocity = generateMaxwellianFluxVelocity(
      unit_normal,
      zero_bulk_velocity,
      temperature,
      mass,
      generator,
      velocity_dims
    );
    const double normal_speed = velocity * unit_normal;
    mfem::Vector tangential_velocity = velocity;
    tangential_velocity.Add(-normal_speed, unit_normal);

    statistics.min_normal_speed = std::min(statistics.min_normal_speed, normal_speed);
    statistics.mean_normal_speed += normal_speed / num_samples;
    statistics.mean_squared_normal_speed += normal_speed * normal_speed / num_samples;
    statistics.mean_tangential_velocity.Add(1.0 / num_samples, tangential_velocity);
    statistics.mean_squared_tangential_speed += (tangential_velocity * tangential_velocity) / num_samples;
  }
  return statistics;
}

void testFluxVelocitiesAreFluxWeightedHalfMaxwellian(const mfem::Vector& inward_unit_normal, int velocity_dims) {
  constexpr double temperature = 11600.0;
  constexpr int num_samples = 40000;
  constexpr double relative_tolerance = 0.05;
  const double thermal_speed = std::sqrt(constants::boltzmann_constant * temperature / mass);
  const int num_tangential_dims = velocity_dims - 1;

  const FluxVelocityStatistics statistics = sampleFluxVelocityStatistics(
    inward_unit_normal, temperature, num_samples, velocity_dims);

  EXPECT_GT(statistics.min_normal_speed, 0.0);

  const double expected_mean_normal_speed = thermal_speed * std::sqrt(M_PI / 2.0);
  EXPECT_NEAR(statistics.mean_normal_speed, expected_mean_normal_speed, relative_tolerance * expected_mean_normal_speed);

  const double expected_mean_squared_normal_speed = 2.0 * thermal_speed * thermal_speed;
  EXPECT_NEAR(
    statistics.mean_squared_normal_speed,
    expected_mean_squared_normal_speed,
    relative_tolerance * expected_mean_squared_normal_speed);

  for (int dimension = 0; dimension < 3; dimension++) {
    EXPECT_NEAR(statistics.mean_tangential_velocity[dimension], 0.0, relative_tolerance * thermal_speed);
  }

  const double expected_mean_squared_tangential_speed = num_tangential_dims * thermal_speed * thermal_speed;
  EXPECT_NEAR(
    statistics.mean_squared_tangential_speed,
    expected_mean_squared_tangential_speed,
    relative_tolerance * std::max(expected_mean_squared_tangential_speed, thermal_speed * thermal_speed));
}

TEST(GenerateMaxwellianVelocity, FluxVelocitiesAreFluxWeightedHalfMaxwellianForAxisAlignedNormal) {
  constexpr int num_velocity_dims = 3;
  testFluxVelocitiesAreFluxWeightedHalfMaxwellian(mfem::Vector({1.0, 0.0, 0.0}), num_velocity_dims);
  testFluxVelocitiesAreFluxWeightedHalfMaxwellian(mfem::Vector({0.0, -1.0, 0.0}), num_velocity_dims);
}

TEST(GenerateMaxwellianVelocity, FluxVelocitiesAreFluxWeightedHalfMaxwellianForObliqueNormal) {
  mfem::Vector oblique_normal({1.0, -2.0, 0.5});
  oblique_normal /= oblique_normal.Norml2();
  constexpr int num_velocity_dims = 3;
  testFluxVelocitiesAreFluxWeightedHalfMaxwellian(oblique_normal, num_velocity_dims);
}

TEST(GenerateMaxwellianVelocity, FluxVelocitiesRespectReducedVelocityDimensions) {
  constexpr int num_velocity_dims = 1;
  testFluxVelocitiesAreFluxWeightedHalfMaxwellian(mfem::Vector({-1.0, 0.0, 0.0}), num_velocity_dims);

  constexpr double temperature = 300.0;
  RandomNumberGenerator generator;
  const mfem::Vector velocity = generateMaxwellianFluxVelocity(
    mfem::Vector({1.0, 0.0, 0.0}),
    zero_bulk_velocity,
    temperature,
    mass,
    generator,
    num_velocity_dims);
  EXPECT_DOUBLE_EQ(velocity[1], 0.0);
  EXPECT_DOUBLE_EQ(velocity[2], 0.0);
}

TEST(GenerateMaxwellianVelocity, StandardNormalPdfMatchesKnownValues) {
  EXPECT_DOUBLE_EQ(standardNormalPdf(0.0), 1.0 / std::sqrt(2.0 * std::numbers::pi));
  EXPECT_DOUBLE_EQ(standardNormalPdf(-1.5), standardNormalPdf(1.5));
  EXPECT_NEAR(standardNormalPdf(1.0), 0.24197072451914337, 1.0e-15);
}

TEST(GenerateMaxwellianVelocity, StandardNormalCdfMatchesKnownValues) {
  EXPECT_DOUBLE_EQ(standardNormalCdf(0.0), 0.5);
  EXPECT_NEAR(standardNormalCdf(1.959963984540054), 0.975, 1.0e-15);
  EXPECT_NEAR(standardNormalCdf(-1.0) + standardNormalCdf(1.0), 1.0, 1.0e-15);
  // Deep in the lower tail, where 1 + erf(x / sqrt(2)) would round to zero.
  constexpr double lower_tail_value = 7.619853024160527e-24;
  EXPECT_NEAR(standardNormalCdf(-10.0), lower_tail_value, 1.0e-12 * lower_tail_value);
}

// Analytic statistics of the normalized normal speed w = (v_n - u_n) / sigma of particles crossing a surface
// from a Maxwellian drifting with normal speed ratio s = u_n / sigma, whose density is proportional to
// (w + s) exp(-w^2 / 2) for w > -s. These are written independently of the sampler's survival function.
double driftingFluxNormalization(double s) {
  return standardNormalPdf(s) + s * standardNormalCdf(s);
}

double driftingFluxMeanNormalizedNormalSpeed(double s) {
  return standardNormalCdf(s) / driftingFluxNormalization(s);
}

double driftingFluxMeanSquaredNormalizedNormalSpeed(double s) {
  return (2.0 * standardNormalPdf(s) + s * standardNormalCdf(s)) / driftingFluxNormalization(s);
}

double driftingFluxNormalizedNormalSpeedCdf(double w, double s) {
  if (w <= -s) return 0.0;
  return (standardNormalPdf(s) - standardNormalPdf(w) + s * (standardNormalCdf(w) - standardNormalCdf(-s)))
    / driftingFluxNormalization(s);
}

struct DriftingFluxVelocitySamples {
  std::vector<double> normal_speeds;
  std::vector<mfem::Vector> tangential_velocities;
};

DriftingFluxVelocitySamples sampleDriftingFluxVelocities(
  const mfem::Vector& inward_unit_normal,
  const mfem::Vector& bulk_velocity,
  double temperature,
  double species_mass,
  int num_samples,
  int velocity_dims
) {
  RandomNumberGenerator generator;
  DriftingFluxVelocitySamples samples;
  for (int i = 0; i < num_samples; i++) {
    const mfem::Vector velocity = generateMaxwellianFluxVelocity(
      inward_unit_normal,
      bulk_velocity,
      temperature,
      species_mass,
      generator,
      velocity_dims
    );
    const double normal_speed = velocity * inward_unit_normal;
    mfem::Vector tangential_velocity = velocity;
    tangential_velocity.Add(-normal_speed, inward_unit_normal);

    samples.normal_speeds.push_back(normal_speed);
    samples.tangential_velocities.push_back(tangential_velocity);
  }
  return samples;
}

void testNormalSpeedsAreDriftingFluxWeighted(
  const mfem::Vector& inward_unit_normal,
  double normal_speed_ratio,
  double temperature,
  double species_mass,
  int velocity_dims
) {
  constexpr int num_samples = 40000;
  const double thermal_speed = std::sqrt(constants::boltzmann_constant * temperature / species_mass);
  const double normal_drift_speed = normal_speed_ratio * thermal_speed;
  mfem::Vector bulk_velocity = inward_unit_normal;
  bulk_velocity *= normal_drift_speed;

  const DriftingFluxVelocitySamples samples = sampleDriftingFluxVelocities(
    inward_unit_normal, bulk_velocity, temperature, species_mass, num_samples, velocity_dims);

  std::vector<double> normalized_normal_speeds;
  for (const double normal_speed : samples.normal_speeds) {
    EXPECT_GT(normal_speed, 0.0);
    normalized_normal_speeds.push_back((normal_speed - normal_drift_speed) / thermal_speed);
  }

  double mean = 0.0;
  double mean_square = 0.0;
  for (const double w : normalized_normal_speeds) {
    mean += w / num_samples;
    mean_square += w * w / num_samples;
  }
  // At least four and three standard errors, respectively, for every normal speed ratio tested.
  constexpr double mean_tolerance = 0.02;
  constexpr double mean_square_tolerance = 0.05;
  EXPECT_NEAR(mean, driftingFluxMeanNormalizedNormalSpeed(normal_speed_ratio), mean_tolerance);
  EXPECT_NEAR(mean_square, driftingFluxMeanSquaredNormalizedNormalSpeed(normal_speed_ratio), mean_square_tolerance);

  // Kolmogorov-Smirnov distance between the empirical and analytic distributions,
  // with a tolerance above the 1% critical value 1.63 / sqrt(num_samples).
  std::sort(normalized_normal_speeds.begin(), normalized_normal_speeds.end());
  double max_cdf_discrepancy = 0.0;
  for (int i = 0; i < num_samples; i++) {
    const double analytic_cdf = driftingFluxNormalizedNormalSpeedCdf(normalized_normal_speeds[i], normal_speed_ratio);
    max_cdf_discrepancy = std::max({
      max_cdf_discrepancy,
      std::abs(analytic_cdf - static_cast<double>(i) / num_samples),
      std::abs(analytic_cdf - static_cast<double>(i + 1) / num_samples)});
  }
  constexpr double cdf_tolerance = 0.01;
  EXPECT_LT(max_cdf_discrepancy, cdf_tolerance);
}

TEST(GenerateMaxwellianVelocity, DriftingFluxNormalSpeedsMatchAnalyticDistributionForAxisAlignedNormal) {
  constexpr double temperature = 11600.0;
  constexpr int num_velocity_dims = 3;
  for (const double normal_speed_ratio : {-3.0, -1.0, 0.5, 3.0}) {
    SCOPED_TRACE("normal speed ratio " + std::to_string(normal_speed_ratio));
    testNormalSpeedsAreDriftingFluxWeighted(
      mfem::Vector({1.0, 0.0, 0.0}), normal_speed_ratio, temperature, mass, num_velocity_dims);
  }
}

TEST(GenerateMaxwellianVelocity, DriftingFluxNormalSpeedsMatchAnalyticDistributionForObliqueNormal) {
  mfem::Vector oblique_normal({1.0, -2.0, 0.5});
  oblique_normal /= oblique_normal.Norml2();
  constexpr double temperature = 11600.0;
  constexpr int num_velocity_dims = 3;
  for (const double normal_speed_ratio : {-1.0, 3.0}) {
    SCOPED_TRACE("normal speed ratio " + std::to_string(normal_speed_ratio));
    testNormalSpeedsAreDriftingFluxWeighted(
      oblique_normal, normal_speed_ratio, temperature, mass, num_velocity_dims);
  }
}

TEST(GenerateMaxwellianVelocity, DriftingFluxNormalSpeedsMatchAnalyticDistributionForFastDrift) {
  constexpr double temperature = 11600.0;
  constexpr int num_velocity_dims = 1;
  for (const double normal_speed_ratio : {50.0, 500.0}) {
    SCOPED_TRACE("normal speed ratio " + std::to_string(normal_speed_ratio));
    testNormalSpeedsAreDriftingFluxWeighted(
      mfem::Vector({-1.0, 0.0, 0.0}), normal_speed_ratio, temperature, mass, num_velocity_dims);
  }
}

TEST(GenerateMaxwellianVelocity, DriftingFluxNormalSpeedsMatchAnalyticDistributionForColdElectronBeam) {
  // A 1 keV electron beam with a temperature of 0.1 eV, for which u_n / sigma is about 140.
  const double beam_speed = std::sqrt(2.0 * 1.0e3 * constants::elementary_charge / constants::electron_mass);
  const double temperature = 0.1 * constants::elementary_charge / constants::boltzmann_constant;
  const double thermal_speed = std::sqrt(constants::boltzmann_constant * temperature / constants::electron_mass);
  constexpr int num_velocity_dims = 1;
  testNormalSpeedsAreDriftingFluxWeighted(
    mfem::Vector({1.0, 0.0, 0.0}), beam_speed / thermal_speed, temperature, constants::electron_mass, num_velocity_dims);
}

TEST(GenerateMaxwellianVelocity, DriftingFluxTangentialVelocitiesAreMaxwellianAboutTangentialDrift) {
  mfem::Vector inward_unit_normal({1.0, -2.0, 0.5});
  inward_unit_normal /= inward_unit_normal.Norml2();
  constexpr double temperature = 11600.0;
  constexpr int num_samples = 40000;
  constexpr int num_velocity_dims = 3;
  constexpr int num_tangential_dims = num_velocity_dims - 1;
  constexpr double relative_tolerance = 0.05;
  const double thermal_speed = std::sqrt(constants::boltzmann_constant * temperature / mass);

  const mfem::Vector nominal_bulk_velocity({3.0 * thermal_speed, 2.0 * thermal_speed, -1.0 * thermal_speed});
  mfem::Vector nominal_tangential_drift = nominal_bulk_velocity;
  nominal_tangential_drift.Add(-(nominal_bulk_velocity * inward_unit_normal), inward_unit_normal);

  const DriftingFluxVelocitySamples samples = sampleDriftingFluxVelocities(
    inward_unit_normal, nominal_bulk_velocity, temperature, mass, num_samples, num_velocity_dims);

  mfem::Vector mean_tangential_velocity({0.0, 0.0, 0.0});
  for (const mfem::Vector& tangential_velocity : samples.tangential_velocities) {
    mean_tangential_velocity.Add(1.0 / num_samples, tangential_velocity);
  }
  for (int dimension = 0; dimension < 3; dimension++) {
    EXPECT_NEAR(
      mean_tangential_velocity[dimension], nominal_tangential_drift[dimension], relative_tolerance * thermal_speed);
  }

  double mean_squared_peculiar_tangential_speed = 0.0;
  for (const mfem::Vector& tangential_velocity : samples.tangential_velocities) {
    mfem::Vector peculiar_tangential_velocity = tangential_velocity;
    peculiar_tangential_velocity -= nominal_tangential_drift;
    mean_squared_peculiar_tangential_speed += (peculiar_tangential_velocity * peculiar_tangential_velocity) / num_samples;
  }
  const double expected_mean_squared_peculiar_tangential_speed = num_tangential_dims * thermal_speed * thermal_speed;
  EXPECT_NEAR(
    mean_squared_peculiar_tangential_speed,
    expected_mean_squared_peculiar_tangential_speed,
    relative_tolerance * expected_mean_squared_peculiar_tangential_speed);
}

TEST(GenerateMaxwellianVelocity, DriftingFluxVelocitiesRespectReducedVelocityDimensions) {
  constexpr double temperature = 300.0;
  constexpr int num_velocity_dims = 1;
  const double thermal_speed = std::sqrt(constants::boltzmann_constant * temperature / mass);
  const mfem::Vector bulk_velocity({10.0 * thermal_speed, 0.0, 0.0});
  RandomNumberGenerator generator;
  const mfem::Vector velocity = generateMaxwellianFluxVelocity(
    mfem::Vector({1.0, 0.0, 0.0}),
    bulk_velocity,
    temperature,
    mass,
    generator,
    num_velocity_dims);
  EXPECT_GT(velocity[0], 0.0);
  EXPECT_DOUBLE_EQ(velocity[1], 0.0);
  EXPECT_DOUBLE_EQ(velocity[2], 0.0);
}

} // namespace
