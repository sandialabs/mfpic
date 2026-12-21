#pragma once

#include <libmfpic/Constants.hpp>
#include <libmfpic/RandomNumberGenerator.hpp>

#include <mfem/mfem.hpp>

namespace mfpic {

/**
 * @brief Generate a three-dimensional velocity vector from a drifting Maxwellian distribution.
 *
 * @param[in]     bulk_velocity              Bulk (mean) velocity of distribution.
 * @param[in]     temperature                Temperature of distribution.
 * @param[in]     mass                       Mass of species.
 * @param[in,out] generator                  Random number generator.
 *
 * @returns Velocity randomly drawn the requested drifting Maxwellian distribution.
 */
mfem::Vector generateMaxwellianVelocity(
  const mfem::Vector& bulk_velocity,
  double temperature,
  double mass,
  RandomNumberGenerator& generator,
  const int velocity_dims=3
);

/**
 * @brief Generate the velocity of a particle crossing a surface from a drifting Maxwellian gas.
 *
 * With \f$ u_n = \vec{u} \cdot \hat{n} \f$ the drift along @a normal, the component along @a normal is drawn from
 * the flux-weighted distribution \f$ f(v_n) \propto v_n \exp(-(v_n - u_n)^2 / 2\sigma^2) \f$
 * for \f$ v_n = \vec{v} \cdot \hat{n} > 0 \f$, where \f$ \sigma = \sqrt{k_B T / m} \f$.
 * The components perpendicular to @a normal are drawn from a Maxwellian about the tangential part of @a bulk_velocity.
 * For zero @a bulk_velocity the normal component follows the Rayleigh distribution
 * \f$ f(v_n) \propto v_n \exp(-v_n^2 / 2\sigma^2) \f$.
 * The drift may be much faster than the thermal speed, to model a nearly cold beam.
 *
 * @param[in]     normal             Normal vector of surface that the particle crosses, of length 3.
 * @param[in]     bulk_velocity      Bulk (mean) velocity of the gas, of length 3.
 *                                   Components beyond @a velocity_dims must be zero.
 * @param[in]     temperature        Temperature of distribution, must be positive.
 * @param[in]     mass               Mass of species.
 * @param[in,out] generator          Random number generator.
 * @param[in]     velocity_dims      Number of velocity dimensions.
 *
 * @returns Velocity having a positive component along @a normal.
 */
mfem::Vector generateMaxwellianFluxVelocity(
  const mfem::Vector& normal,
  const mfem::Vector& bulk_velocity,
  double temperature,
  double mass,
  RandomNumberGenerator& generator,
  int velocity_dims
);

/**
 * @brief Evaluate the standard normal probability density \f$ \phi(x) = e^{-x^2/2} / \sqrt{2\pi} \f$.
 *
 * @param[in] x Point at which to evaluate the density.
 *
 * @returns Value of the density at @a x.
 */
double standardNormalPdf(double x);

/**
 * @brief Evaluate the standard normal cumulative distribution function \f$ \Phi(x) \f$.
 *
 * This is computed as \f$ \mathrm{erfc}(-x / \sqrt{2}) / 2 \f$, which keeps full relative precision in the lower tail.
 *
 * @param[in] x Point at which to evaluate the cumulative distribution function.
 *
 * @returns Probability that a standard normal random variable is at most @a x.
 */
double standardNormalCdf(double x);

/**
 * @brief Compute the flux per unit number density of a drifting Maxwellian gas crossing a surface.
 *
 * With \f$ s = u_n / \sigma \f$ and \f$ \sigma = \sqrt{k_B T / m} \f$, the flux is
 * \f$ \Gamma / n = \sigma \left( \phi(s) + s \Phi(s) \right) \f$,
 * where \f$ \phi \f$ and \f$ \Phi \f$ are the standard normal density and CDF.
 * This is \f$ \sigma / \sqrt{2\pi} \f$ for zero drift and tends to \f$ u_n \f$ for \f$ u_n \gg \sigma \f$.
 *
 * @param[in] normal_drift_speed Component \f$ u_n \f$ of the bulk velocity along the direction of crossing.
 * @param[in] temperature        Temperature of distribution, must be positive.
 * @param[in] mass               Mass of species.
 *
 * @returns Number of particles crossing per unit area per unit time, per unit number density of the gas.
 */
double maxwellianFluxPerUnitNumberDensity(double normal_drift_speed, double temperature, double mass);

} // namespace mfpic
