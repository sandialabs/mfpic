#pragma once

#include <mfem/mfem.hpp>

#include <vector>

namespace mfpic {

/**
 * @brief Smoother of a value carried by weighted velocity samples, from products of marginal histograms.
 *
 * Each velocity dimension is split into equal-width bins spanning the samples' range.
 * The smoothed value at a velocity \f$ v \f$ in bins \f$ (b_1, \dots, b_d) \f$ is
 * \f[
 *   \hat W(v) = \frac{H}{G} \prod_k \frac{h_k(b_k) / H}{g_k(b_k) / G},
 * \f]
 * where \f$ g_k \f$ and \f$ h_k \f$ are the marginal histograms in dimension \f$ k \f$ of the sample weights \f$ w_j \f$
 * and of \f$ w_j W_j \f$, and \f$ G \f$ and \f$ H \f$ are their totals.
 * This is the ratio of the rank-1 (independent dimensions) histogram estimates of the two weighted densities.
 * With one bin, it is the weighted mean of the values.
 */
class ProductHistogramSmoother {
public:
  /**
   * @brief Ctor.
   *
   * @param[in] velocities         Sample velocities, all of the same size.
   * @param[in] weights            Nonnegative sample weights, one per velocity.
   * @param[in] values             Sample values \f$ W_j \f$, one per velocity.
   * @param[in] bins_per_dimension Number of bins in each velocity dimension. A dimension in which all samples
   *                               have the same velocity has a single bin.
   */
  ProductHistogramSmoother(
    const std::vector<mfem::Vector>& velocities,
    const std::vector<double>& weights,
    const std::vector<double>& values,
    int bins_per_dimension
  );

  /**
   * @brief Smoothed value at a velocity.
   *
   * Velocities outside the samples' range take the value of the nearest edge bin.
   * The result is not finite if there are no samples or a marginal bin of the velocity has no weight.
   *
   * @param[in] velocity Velocity at which to evaluate the smoother.
   *
   * @returns Smoothed value at @a velocity.
   */
  double evaluate(const mfem::Vector& velocity) const;

  /**
   * @brief Weighted mean of the sample values, \f$ H / G \f$.
   *
   * @returns Weighted mean of the sample values (not finite if there are no samples).
   */
  double meanValue() const;

private:
  int binIndex_(int dimension, double velocity_component) const;

  int bins_per_dimension_;
  std::vector<double> lower_;
  std::vector<double> bin_width_;
  double mean_value_ = 0.0;
  /// value_ratios_[k][b]: (h_k(b) / H) / (g_k(b) / G).
  std::vector<std::vector<double>> value_ratios_;
};

} // namespace mfpic
