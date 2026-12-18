#include <libmfpic/ProductHistogramSmoother.hpp>
#include <libmfpic/RandomNumberGenerator.hpp>

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <cmath>
#include <ranges>

namespace {

using namespace mfpic;
using namespace ::testing;

TEST(ProductHistogramSmoother, ConstantValueIsReproducedEverywhere) {
  RandomNumberGenerator generator(13);
  std::normal_distribution<double> normal;
  std::uniform_real_distribution<double> uniform(0.5, 2.0);
  std::vector<mfem::Vector> velocities;
  std::vector<double> weights;
  for (int sample = 0; sample < 200; sample++) {
    velocities.push_back(mfem::Vector{normal(generator), normal(generator), normal(generator)});
    weights.push_back(uniform(generator));
  }
  constexpr double value = 3.5;
  const std::vector<double> values(velocities.size(), value);

  constexpr int bins_per_dimension = 3;
  const ProductHistogramSmoother smoother(velocities, weights, values, bins_per_dimension);

  for (const mfem::Vector& velocity : {mfem::Vector{0.0, 0.0, 0.0}, mfem::Vector{-1.5, 2.0, 0.3}, mfem::Vector{9.0, -9.0, 9.0}}) {
    EXPECT_THAT(smoother.evaluate(velocity), DoubleNear(value, 1e-12));
  }
}

TEST(ProductHistogramSmoother, OneBinGivesTheWeightedMeanValue) {
  const std::vector<mfem::Vector> velocities {mfem::Vector{0.0, 1.0}, mfem::Vector{2.0, -1.0}, mfem::Vector{1.0, 3.0}};
  const std::vector<double> weights {1.0, 2.0, 3.0};
  const std::vector<double> values {4.0, 5.0, 6.0};

  constexpr int bins_per_dimension = 1;
  const ProductHistogramSmoother smoother(velocities, weights, values, bins_per_dimension);

  const double total_weight = std::reduce(weights.begin(), weights.end());
  double weighted_mean = 0.0;
  for (auto&& [weight, value] : std::views::zip(weights, values)) {
    weighted_mean += weight * value / total_weight;
  }
  EXPECT_DOUBLE_EQ(smoother.evaluate(mfem::Vector{0.5, 0.5}), weighted_mean);
}

TEST(ProductHistogramSmoother, InOneDimensionGivesTheWeightedMeanValueInEachBin) {
  const std::vector<mfem::Vector> velocities {mfem::Vector{0.0}, mfem::Vector{0.5}, mfem::Vector{1.5}, mfem::Vector{3.0}};
  const std::vector<double> weights {1.0, 3.0, 2.0, 1.0};
  const std::vector<double> values {2.0, 6.0, 7.0, 1.0};

  constexpr int bins_per_dimension = 3;
  const ProductHistogramSmoother smoother(velocities, weights, values, bins_per_dimension);

  EXPECT_DOUBLE_EQ(smoother.evaluate(mfem::Vector{0.2}), (1.0 * 2.0 + 3.0 * 6.0) / 4.0);
  EXPECT_DOUBLE_EQ(smoother.evaluate(mfem::Vector{1.2}), 7.0);
  EXPECT_DOUBLE_EQ(smoother.evaluate(mfem::Vector{2.9}), 1.0);
}

TEST(ProductHistogramSmoother, SeparableValueOnAFullGridIsReproducedExactly) {
  constexpr int bins_per_dimension = 3;
  const std::vector<double> x_factors {1.0, 2.0, 4.0};
  const std::vector<double> y_factors {3.0, 0.5, 1.0};
  std::vector<mfem::Vector> velocities;
  std::vector<double> weights;
  std::vector<double> values;
  for (int i = 0; i < bins_per_dimension; i++) {
    for (int j = 0; j < bins_per_dimension; j++) {
      velocities.push_back(mfem::Vector{1.0 * i, 10.0 * j});
      weights.push_back(1.0);
      values.push_back(x_factors[i] * y_factors[j]);
    }
  }

  const ProductHistogramSmoother smoother(velocities, weights, values, bins_per_dimension);

  for (int i = 0; i < bins_per_dimension; i++) {
    for (int j = 0; j < bins_per_dimension; j++) {
      const double expected = x_factors[i] * y_factors[j];
      EXPECT_DOUBLE_EQ(smoother.evaluate(mfem::Vector{1.0 * i, 10.0 * j}), expected);
    }
  }
}

TEST(ProductHistogramSmoother, VelocitiesOutsideTheSampleRangeUseTheEdgeBins) {
  const std::vector<mfem::Vector> velocities {mfem::Vector{0.0}, mfem::Vector{1.0}, mfem::Vector{2.0}};
  const std::vector<double> weights {1.0, 1.0, 1.0};
  const std::vector<double> values {2.0, 3.0, 5.0};

  constexpr int bins_per_dimension = 3;
  const ProductHistogramSmoother smoother(velocities, weights, values, bins_per_dimension);

  EXPECT_DOUBLE_EQ(smoother.evaluate(mfem::Vector{-10.0}), values.front());
  EXPECT_DOUBLE_EQ(smoother.evaluate(mfem::Vector{10.0}), values.back());
}

TEST(ProductHistogramSmoother, DimensionWithoutSpreadHasASingleBin) {
  constexpr double y_velocity = 7.0;
  const std::vector<mfem::Vector> velocities {mfem::Vector{0.0, y_velocity}, mfem::Vector{1.0, y_velocity}, mfem::Vector{2.0, y_velocity}};
  const std::vector<double> weights {1.0, 1.0, 1.0};
  const std::vector<double> values {2.0, 3.0, 5.0};

  constexpr int bins_per_dimension = 3;
  const ProductHistogramSmoother smoother(velocities, weights, values, bins_per_dimension);

  EXPECT_DOUBLE_EQ(smoother.evaluate(mfem::Vector{1.0, y_velocity}), 3.0);
  EXPECT_DOUBLE_EQ(smoother.evaluate(mfem::Vector{1.0, -4.0}), 3.0);
}

TEST(ProductHistogramSmoother, EmptyMarginalBinContributesNoFactor) {
  // The middle bin is empty in both dimensions, and the values depend only on the second dimension
  const std::vector<mfem::Vector> velocities {
    mfem::Vector{0.0, 0.0}, mfem::Vector{0.0, 2.0}, mfem::Vector{3.0, 0.0}, mfem::Vector{3.0, 2.0}};
  const std::vector<double> weights {1.0, 1.0, 1.0, 1.0};
  const std::vector<double> values {1.0, 3.0, 1.0, 3.0};

  constexpr int bins_per_dimension = 3;
  const ProductHistogramSmoother smoother(velocities, weights, values, bins_per_dimension);

  EXPECT_DOUBLE_EQ(smoother.evaluate(mfem::Vector{1.5, 2.0}), 3.0);
  EXPECT_DOUBLE_EQ(smoother.evaluate(mfem::Vector{1.5, 1.0}), 2.0);
}

TEST(ProductHistogramSmoother, ValueIsNotFiniteWithoutSamples) {
  constexpr int bins_per_dimension = 3;
  const ProductHistogramSmoother smoother({}, {}, {}, bins_per_dimension);
  EXPECT_FALSE(std::isfinite(smoother.evaluate(mfem::Vector{0.0})));
}

} // namespace
