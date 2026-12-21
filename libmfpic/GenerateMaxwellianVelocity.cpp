#include <libmfpic/GenerateMaxwellianVelocity.hpp>

#include <algorithm>
#include <cmath>
#include <numbers>

namespace mfpic {

namespace {

double standardNormalPdf(double x) {
  return std::exp(-0.5 * x * x) / std::sqrt(2.0 * std::numbers::pi);
}

double standardNormalCdf(double x) {
  return 0.5 * std::erfc(-x / std::numbers::sqrt2);
}

/**
 * @brief Unnormalized survival function of the normalized normal speed of particles crossing a surface.
 *
 * With \f$ w = (v_n - u_n) / \sigma \f$ and \f$ s = u_n / \sigma \f$, the density of \f$ w \f$ is proportional
 * to \f$ (w + s) \phi(w) \f$ for \f$ w > -s \f$, whose integral from @a w to infinity is
 * \f$ \phi(w) + s \Phi(-w) \f$, where \f$ \phi \f$ and \f$ \Phi \f$ are the standard normal density and CDF.
 * Both terms are nonnegative when \f$ s \ge 0 \f$, so there is no cancellation.
 */
double driftingFluxUnnormalizedSurvivalFunction(double w, double normal_speed_ratio) {
  return standardNormalPdf(w) + normal_speed_ratio * standardNormalCdf(-w);
}

/**
 * @brief Draw the normalized normal speed \f$ w = (v_n - u_n) / \sigma \f$ for an inward drift, @a normal_speed_ratio > 0,
 * by bisecting the survival function at a uniformly random value.
 *
 * Working with \f$ w \f$ rather than \f$ v_n \f$ keeps the bracket of order one even when the drift is much faster
 * than the thermal speed. The bracket is cut off where the survival function is one or zero to double precision.
 * Bisection halves the bracket each iteration, so it stops after a fixed number of iterations set by the tolerance.
 */
double invertDriftingFluxSurvivalFunction(double normal_speed_ratio, RandomNumberGenerator& generator) {
  constexpr double normalized_speed_cutoff = 40.0;
  constexpr double normalized_speed_tolerance = 1.0e-12;
  constexpr int max_bisection_iterations = 50;

  std::uniform_real_distribution<double> uniform_distribution(0.0, 1.0);
  const double survival_probability = 1.0 - uniform_distribution(generator);
  const double total = driftingFluxUnnormalizedSurvivalFunction(-normal_speed_ratio, normal_speed_ratio);

  double lower = std::max(-normal_speed_ratio, -normalized_speed_cutoff);
  double upper = normalized_speed_cutoff;
  for (
    int iteration = 0;
    iteration < max_bisection_iterations and upper - lower > normalized_speed_tolerance;
    iteration++
  ) {
    const double middle = 0.5 * (lower + upper);
    if (driftingFluxUnnormalizedSurvivalFunction(middle, normal_speed_ratio) > survival_probability * total) {
      lower = middle;
    } else {
      upper = middle;
    }
  }
  return 0.5 * (lower + upper);
}

/**
 * @brief Draw the normal speed for a nonpositive drift, @a normal_speed_ratio <= 0.
 *
 * Candidates are drawn from the non-drifting flux-weighted (Rayleigh) distribution
 * \f$ v_n \exp(-v_n^2 / 2\sigma^2) \f$ and accepted with probability \f$ \exp(s v_n / \sigma) \le 1 \f$,
 * which gives \f$ v_n \exp(-(v_n - u_n)^2 / 2\sigma^2) \f$.
 * The survival function approach is avoided here because it cancels and underflows for strongly outward drifts.
 * For zero drift every candidate is accepted, so no acceptance draw is made.
 */
double rejectionSampleOutwardDriftingFluxNormalSpeed(
  double normal_speed_ratio,
  double thermal_speed,
  RandomNumberGenerator& generator
) {
  constexpr double weibull_a_to_get_rayleigh_distribution = 2;
  const double weibull_b_to_get_rayleigh_distribution = std::numbers::sqrt2 * thermal_speed;
  std::weibull_distribution<double> normal_speed_distribution(
    weibull_a_to_get_rayleigh_distribution,
    weibull_b_to_get_rayleigh_distribution);
  std::uniform_real_distribution<double> acceptance_distribution(0.0, 1.0);

  while (true) {
    const double normal_speed = normal_speed_distribution(generator);
    if (normal_speed_ratio == 0.0) return normal_speed;
    if (acceptance_distribution(generator) < std::exp(normal_speed_ratio * normal_speed / thermal_speed)) {
      return normal_speed;
    }
  }
}

} // namespace

mfem::Vector generateMaxwellianVelocity(
  const mfem::Vector& bulk_velocity,
  double temperature,
  double mass,
  RandomNumberGenerator& generator,
  const int velocity_dims
) {
  assert(bulk_velocity.Size() == 3);
  assert(temperature >= 0.0);
  assert(mass > 0.0);

  const double thermal_speed = sqrt(constants::boltzmann_constant * temperature / mass);
  mfem::Vector velocity = bulk_velocity;
  if (thermal_speed > 0.0) {
    constexpr double peculiar_velocity_distribution_mean = 0.0;
    std::normal_distribution<double> peculiar_velocity_distribution(peculiar_velocity_distribution_mean, thermal_speed);

    for (int dimension = 0; dimension < velocity_dims; dimension++)
      velocity[dimension] += peculiar_velocity_distribution(generator);
  }

  return velocity;
}

mfem::Vector generateMaxwellianFluxVelocity(
  const mfem::Vector& normal,
  const mfem::Vector& bulk_velocity,
  double temperature,
  double mass,
  RandomNumberGenerator& generator,
  int velocity_dims
) {
  assert(normal.Size() == 3);
  assert(bulk_velocity.Size() == 3);
  assert(temperature > 0.0);
  assert(mass > 0.0);
  for (int idim = velocity_dims; idim < 3; idim++) {
    assert(normal[idim] == 0);
    assert(bulk_velocity[idim] == 0);
  }

  mfem::Vector unit_normal = normal;
  unit_normal /= unit_normal.Norml2();

  mfem::Vector velocity = generateMaxwellianVelocity(bulk_velocity, temperature, mass, generator, velocity_dims);

  const double thermal_speed = sqrt(constants::boltzmann_constant * temperature / mass);
  const double normal_speed_ratio = (bulk_velocity * unit_normal) / thermal_speed;
  const double normal_speed = (normal_speed_ratio > 0.0)
    ? thermal_speed * (normal_speed_ratio + invertDriftingFluxSurvivalFunction(normal_speed_ratio, generator))
    : rejectionSampleOutwardDriftingFluxNormalSpeed(normal_speed_ratio, thermal_speed, generator);

  velocity.Add(normal_speed - velocity * unit_normal, unit_normal);

  return velocity;
}

double maxwellianFluxPerUnitNumberDensity(double normal_drift_speed, double temperature, double mass) {
  assert(temperature > 0.0);
  assert(mass > 0.0);

  const double thermal_speed = sqrt(constants::boltzmann_constant * temperature / mass);
  const double normal_speed_ratio = normal_drift_speed / thermal_speed;
  return thermal_speed * (
    standardNormalPdf(normal_speed_ratio) + normal_speed_ratio * standardNormalCdf(normal_speed_ratio));
}

} // namespace mfpic
