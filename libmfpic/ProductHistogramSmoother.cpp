#include <libmfpic/ProductHistogramSmoother.hpp>

#include <algorithm>
#include <cmath>
#include <limits>

namespace mfpic {

ProductHistogramSmoother::ProductHistogramSmoother(
  const std::vector<mfem::Vector>& velocities,
  const std::vector<double>& weights,
  const std::vector<double>& values,
  int bins_per_dimension
) : bins_per_dimension_(bins_per_dimension)
{
  assert(velocities.size() == weights.size());
  assert(weights.size() == values.size());
  assert(std::all_of(
    velocities.cbegin(),
    velocities.cend(),
    [&velocities](mfem::Vector velocity) { return velocity.Size() == velocities[0].Size(); }
  ));
  assert(std::all_of(values.cbegin(), values.cend(), [](double value) { return value > 0; }));

  if (velocities.empty()) {
    mean_value_ = std::numeric_limits<double>::quiet_NaN();
    return;
  }
  const int velocity_dims = velocities.front().Size();
  lower_.assign(velocity_dims, std::numeric_limits<double>::infinity());
  std::vector<double> upper(velocity_dims, -std::numeric_limits<double>::infinity());
  for (const mfem::Vector& velocity : velocities) {
    for (int dimension = 0; dimension < velocity_dims; dimension++) {
      lower_[dimension] = std::min(lower_[dimension], velocity(dimension));
      upper[dimension] = std::max(upper[dimension], velocity(dimension));
    }
  }
  bin_width_.resize(velocity_dims);
  for (int dimension = 0; dimension < velocity_dims; dimension++) {
    bin_width_[dimension] = (upper[dimension] - lower_[dimension]) / bins_per_dimension_;
  }

  std::vector<std::vector<double>> weight_histograms(velocity_dims, std::vector<double>(bins_per_dimension_, 0.0));
  std::vector<std::vector<double>> value_histograms = weight_histograms;
  double total_weight = 0.0;
  double total_weighted_value = 0.0;
  for (size_t sample = 0; sample < velocities.size(); sample++) {
    total_weight += weights[sample];
    total_weighted_value += weights[sample] * values[sample];
    for (int dimension = 0; dimension < velocity_dims; dimension++) {
      const int bin = binIndex_(dimension, velocities[sample](dimension));
      weight_histograms[dimension][bin] += weights[sample];
      value_histograms[dimension][bin] += weights[sample] * values[sample];
    }
  }

  mean_value_ = total_weighted_value / total_weight;
  value_ratios_.assign(velocity_dims, std::vector<double>(bins_per_dimension_));
  for (int dimension = 0; dimension < velocity_dims; dimension++) {
    for (int bin = 0; bin < bins_per_dimension_; bin++) {
      value_ratios_[dimension][bin] = weight_histograms[dimension][bin] > 0.0
        ? (value_histograms[dimension][bin] / total_weighted_value) / (weight_histograms[dimension][bin] / total_weight)
        : 1.0;
    }
  }
}

double ProductHistogramSmoother::evaluate(const mfem::Vector& velocity) const {
  double value = mean_value_;
  for (size_t dimension = 0; dimension < value_ratios_.size(); dimension++) {
    value *= value_ratios_[dimension][binIndex_(dimension, velocity(dimension))];
  }
  return value;
}

int ProductHistogramSmoother::binIndex_(int dimension, double velocity_component) const {
  if (not (bin_width_[dimension] > 0.0)) {
    return 0;
  }
  const int bin = std::floor((velocity_component - lower_[dimension]) / bin_width_[dimension]);
  return std::clamp(bin, 0, bins_per_dimension_ - 1);
}

} // namespace mfpic
