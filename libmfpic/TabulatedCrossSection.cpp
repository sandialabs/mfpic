#include <libmfpic/Errors.hpp>
#include <libmfpic/TabulatedCrossSection.hpp>

#include <algorithm>
#include <cassert>
#include <cmath>
#include <iterator>
#include <utility>

namespace mfpic {

namespace {

double centerOfMassEnergy(double relative_speed, double reduced_mass) {
  return 0.5 * reduced_mass * relative_speed * relative_speed;
}

double relativeSpeed(double energy, double reduced_mass) {
  assert(reduced_mass > 0);
  assert(energy >= 0);
  return std::sqrt(2.0 * energy / reduced_mass);
}

} // namespace

TabulatedCrossSection::TabulatedCrossSection(std::vector<double> energies, std::vector<double> cross_sections)
: energies_(std::move(energies)), cross_sections_(std::move(cross_sections))
{
  if (energies_.empty()) {
    errorWithUserMessage("A tabulated cross section needs at least one entry.");
  }
  if (energies_.size() != cross_sections_.size()) {
    errorWithUserMessage("A tabulated cross section needs as many cross sections as energies.");
  }
  const bool energies_are_valid = std::ranges::all_of(energies_, [](double energy) {return std::isfinite(energy);}) and
    energies_.front() >= 0.0 and
    std::ranges::adjacent_find(energies_, std::ranges::greater_equal{}) == energies_.end();
  if (not energies_are_valid) {
    errorWithUserMessage("Tabulated cross section energies must be finite, nonnegative, and strictly increasing.");
  }
  const bool cross_sections_are_valid = std::ranges::all_of(cross_sections_, [](double cross_section) {
    return std::isfinite(cross_section) and cross_section >= 0.0;
  });
  if (not cross_sections_are_valid) {
    errorWithUserMessage("Tabulated cross sections must be finite and nonnegative.");
  }
}

double TabulatedCrossSection::evaluate(double relative_speed, double reduced_mass) const {
  return evaluateAtEnergy(centerOfMassEnergy(relative_speed, reduced_mass));
}

double TabulatedCrossSection::evaluateAtEnergy(double energy) const {
  if (energy < energies_.front()) return 0.0;
  if (energy >= energies_.back()) return cross_sections_.back();

  const int upper = std::distance(energies_.begin(), std::ranges::upper_bound(energies_, energy));
  const int lower = upper - 1;
  const double fraction = (energy - energies_[lower]) / (energies_[upper] - energies_[lower]);
  return cross_sections_[lower] + fraction * (cross_sections_[upper] - cross_sections_[lower]);
}

double TabulatedCrossSection::maxCrossSectionTimesRelativeSpeed(double reduced_mass, double max_relative_speed) const {
  const double max_energy = centerOfMassEnergy(max_relative_speed, reduced_mass);

  std::vector<double> candidate_energies = {max_energy};
  for (int i = 0; i < std::ssize(energies_) and energies_[i] <= max_energy; ++i) {
    candidate_energies.push_back(energies_[i]);
    if (i + 1 == std::ssize(energies_)) break;

    const double slope = (cross_sections_[i + 1] - cross_sections_[i]) / (energies_[i + 1] - energies_[i]);
    if (slope < 0.0) {
      const double stationary_energy = (slope * energies_[i] - cross_sections_[i]) / (3.0 * slope);
      if (energies_[i] < stationary_energy and stationary_energy < std::min(energies_[i + 1], max_energy)) {
        candidate_energies.push_back(stationary_energy);
      }
    }
  }

  double max_product = 0.0;
  for (const double energy : candidate_energies) {
    max_product = std::max(max_product, evaluateAtEnergy(energy) * relativeSpeed(energy, reduced_mass));
  }
  return max_product;
}

} // namespace mfpic
