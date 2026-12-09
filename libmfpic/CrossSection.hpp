#pragma once

namespace mfpic {

/**
 * @brief Collision cross section of a pair of particles as a function of their relative speed.
 *
 * The cross section depends on the pair only through the magnitude of the relative velocity and the reduced mass
 * \f$ \mu = m_1 m_2 / (m_1 + m_2) \f$, so the center-of-mass energy is \f$ \varepsilon = \mu g^2 / 2 \f$.
 */
class CrossSection {
public:
  virtual ~CrossSection() = default;

  /**
   * @brief Evaluate the cross section.
   *
   * @param[in] relative_speed Magnitude of the relative velocity of the pair [m/s].
   * @param[in] reduced_mass   Reduced mass of the pair [kg].
   *
   * @returns Cross section [m^2].
   */
  virtual double evaluate(double relative_speed, double reduced_mass) const = 0;

  /**
   * @brief Upper bound of the cross section times the relative speed, used as the majorant for null collisions.
   *
   * @param[in] reduced_mass       Reduced mass of the pair [kg].
   * @param[in] max_relative_speed Largest relative speed over which to bound [m/s].
   *
   * @returns Upper bound of \f$ \sigma(g) g \f$ for \f$ 0 \le g \le \f$ @a max_relative_speed [m^3/s].
   */
  virtual double maxCrossSectionTimesRelativeSpeed(double reduced_mass, double max_relative_speed) const = 0;
};

} // namespace mfpic
