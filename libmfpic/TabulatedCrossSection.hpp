#pragma once

#include <libmfpic/CrossSection.hpp>

#include <vector>

namespace mfpic {

/**
 * @brief Cross section linearly interpolated in center-of-mass energy from a table.
 *
 * Below the first tabulated energy the cross section is zero, so a table starting at a process threshold gives no
 * collisions below it. Above the last tabulated energy the cross section is the last tabulated value.
 */
class TabulatedCrossSection : public CrossSection {
public:
  /**
   * @brief Construct from a table.
   *
   * @throws If the table is empty, the sizes differ, the energies are negative or not strictly increasing, or any
   *         cross section is negative or not finite.
   *
   * @param[in] energies       Center-of-mass energies [J].
   * @param[in] cross_sections Cross sections at @a energies [m^2].
   */
  TabulatedCrossSection(std::vector<double> energies, std::vector<double> cross_sections);

  double evaluate(double relative_speed, double reduced_mass) const override;

  double maxCrossSectionTimesRelativeSpeed(double reduced_mass, double max_relative_speed) const override;

  /**
   * @brief Evaluate the cross section at a center-of-mass energy.
   *
   * @param[in] energy Center-of-mass energy [J].
   *
   * @returns Cross section [m^2].
   */
  double evaluateAtEnergy(double energy) const;

private:
  std::vector<double> energies_;
  std::vector<double> cross_sections_;
};

} // namespace mfpic
