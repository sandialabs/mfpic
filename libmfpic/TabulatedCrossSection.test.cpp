#include <libmfpic/TabulatedCrossSection.hpp>

#include <gtest/gtest.h>

#include <cmath>
#include <limits>

namespace {

using namespace mfpic;

constexpr double reduced_mass = 2.0;

double relativeSpeedAtEnergy(double energy) {
  return std::sqrt(2.0 * energy / reduced_mass);
}

double sampledMaxCrossSectionTimesRelativeSpeed(const TabulatedCrossSection& cross_section, double max_relative_speed) {
  constexpr int num_samples = 100000;
  double max_product = 0.0;
  for (int i = 0; i <= num_samples; ++i) {
    const double relative_speed = max_relative_speed * i / num_samples;
    max_product = std::max(max_product, cross_section.evaluate(relative_speed, reduced_mass) * relative_speed);
  }
  return max_product;
}

TEST(TabulatedCrossSection, InterpolatesLinearlyInEnergyBetweenEntries) {
  const TabulatedCrossSection cross_section({1.0, 3.0}, {2.0, 6.0});

  EXPECT_DOUBLE_EQ(cross_section.evaluateAtEnergy(1.0), 2.0);
  EXPECT_DOUBLE_EQ(cross_section.evaluateAtEnergy(1.5), 3.0);
  EXPECT_DOUBLE_EQ(cross_section.evaluateAtEnergy(2.0), 4.0);
}

TEST(TabulatedCrossSection, IsZeroBelowFirstEnergy) {
  const TabulatedCrossSection cross_section({1.0, 3.0}, {2.0, 6.0});

  EXPECT_EQ(cross_section.evaluateAtEnergy(0.0), 0.0);
  EXPECT_EQ(cross_section.evaluateAtEnergy(0.999), 0.0);
}

TEST(TabulatedCrossSection, IsLastValueAtAndAboveLastEnergy) {
  const TabulatedCrossSection cross_section({1.0, 3.0}, {2.0, 6.0});

  EXPECT_DOUBLE_EQ(cross_section.evaluateAtEnergy(3.0), 6.0);
  EXPECT_DOUBLE_EQ(cross_section.evaluateAtEnergy(1.0e6), 6.0);
}

TEST(TabulatedCrossSection, SingleEntryIsAStepAtItsEnergy) {
  const TabulatedCrossSection cross_section({1.0}, {2.0});

  EXPECT_EQ(cross_section.evaluateAtEnergy(0.5), 0.0);
  EXPECT_DOUBLE_EQ(cross_section.evaluateAtEnergy(1.0), 2.0);
  EXPECT_DOUBLE_EQ(cross_section.evaluateAtEnergy(4.0), 2.0);
}

TEST(TabulatedCrossSection, EvaluatesAtCenterOfMassEnergyOfRelativeSpeed) {
  const TabulatedCrossSection cross_section({0.0, 1.0, 3.0}, {1.0, 2.0, 6.0});
  constexpr double energy = 1.7;

  EXPECT_DOUBLE_EQ(cross_section.evaluate(relativeSpeedAtEnergy(energy), reduced_mass), cross_section.evaluateAtEnergy(energy));
}

TEST(TabulatedCrossSection, RejectsInvalidTables) {
  constexpr double nan = std::numeric_limits<double>::quiet_NaN();
  constexpr double infinity = std::numeric_limits<double>::infinity();

  EXPECT_THROW(TabulatedCrossSection({}, {}), std::logic_error);
  EXPECT_THROW(TabulatedCrossSection({0.0, 1.0}, {1.0}), std::logic_error);
  EXPECT_THROW(TabulatedCrossSection({1.0, 0.0}, {1.0, 1.0}), std::logic_error);
  EXPECT_THROW(TabulatedCrossSection({1.0, 1.0}, {1.0, 1.0}), std::logic_error);
  EXPECT_THROW(TabulatedCrossSection({-1.0, 1.0}, {1.0, 1.0}), std::logic_error);
  EXPECT_THROW(TabulatedCrossSection({0.0, nan, 2.0}, {1.0, 1.0, 1.0}), std::logic_error);
  EXPECT_THROW(TabulatedCrossSection({0.0, infinity}, {1.0, 1.0}), std::logic_error);
  EXPECT_THROW(TabulatedCrossSection({0.0, 1.0}, {1.0, -1.0}), std::logic_error);
  EXPECT_THROW(TabulatedCrossSection({0.0, 1.0}, {1.0, infinity}), std::logic_error);
  EXPECT_THROW(TabulatedCrossSection({0.0, 1.0}, {nan, 1.0}), std::logic_error);
}

TEST(TabulatedCrossSection, MaxCrossSectionTimesRelativeSpeedIsTightForDecreasingCrossSection) {
  const TabulatedCrossSection cross_section({0.0, 1.0, 4.0}, {10.0, 1.0, 0.0});
  const double max_relative_speed = relativeSpeedAtEnergy(10.0);

  const double bound = cross_section.maxCrossSectionTimesRelativeSpeed(reduced_mass, max_relative_speed);
  const double sampled_max = sampledMaxCrossSectionTimesRelativeSpeed(cross_section, max_relative_speed);

  EXPECT_GE(bound, sampled_max);
  EXPECT_NEAR(bound, sampled_max, 1.0e-3 * bound);
}

TEST(TabulatedCrossSection, MaxCrossSectionTimesRelativeSpeedIsTightAtThresholdPeak) {
  const TabulatedCrossSection cross_section({20.0, 40.0, 100.0, 1000.0}, {0.0, 5.0, 3.0, 0.5});
  const double max_relative_speed = relativeSpeedAtEnergy(2000.0);

  const double bound = cross_section.maxCrossSectionTimesRelativeSpeed(reduced_mass, max_relative_speed);
  const double sampled_max = sampledMaxCrossSectionTimesRelativeSpeed(cross_section, max_relative_speed);

  EXPECT_GE(bound, sampled_max);
  EXPECT_NEAR(bound, sampled_max, 1.0e-3 * bound);
}

TEST(TabulatedCrossSection, MaxCrossSectionTimesRelativeSpeedGrowsWithSpeedBeyondTable) {
  const TabulatedCrossSection cross_section({0.0, 1.0}, {1.0, 2.0});
  constexpr double max_energy = 100.0;

  const double bound = cross_section.maxCrossSectionTimesRelativeSpeed(reduced_mass, relativeSpeedAtEnergy(max_energy));

  EXPECT_DOUBLE_EQ(bound, 2.0 * relativeSpeedAtEnergy(max_energy));
}

TEST(TabulatedCrossSection, MaxCrossSectionTimesRelativeSpeedOnlyCountsSpeedsUpToMax) {
  const TabulatedCrossSection cross_section({0.0, 1.0, 2.0}, {1.0, 1.0, 100.0});
  constexpr double max_energy = 1.5;
  const double max_relative_speed = relativeSpeedAtEnergy(max_energy);

  const double bound = cross_section.maxCrossSectionTimesRelativeSpeed(reduced_mass, max_relative_speed);

  EXPECT_DOUBLE_EQ(bound, cross_section.evaluateAtEnergy(max_energy) * max_relative_speed);
}

TEST(TabulatedCrossSection, MaxCrossSectionTimesRelativeSpeedIsZeroBelowFirstEnergy) {
  const TabulatedCrossSection cross_section({10.0, 20.0}, {1.0, 1.0});

  EXPECT_EQ(cross_section.maxCrossSectionTimesRelativeSpeed(reduced_mass, relativeSpeedAtEnergy(5.0)), 0.0);
}

} // namespace
