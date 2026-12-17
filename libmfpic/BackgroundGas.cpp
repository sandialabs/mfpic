#include <libmfpic/BackgroundGas.hpp>
#include <libmfpic/Constants.hpp>
#include <libmfpic/GenerateMaxwellianVelocity.hpp>

#include <cmath>

namespace mfpic {

mfem::Vector BackgroundGas::sampleVelocity(RandomNumberGenerator& generator) const {
  const mfem::Vector zero_bulk_velocity({0.0, 0.0, 0.0});
  return generateMaxwellianVelocity(zero_bulk_velocity, temperature, species.mass, generator);
}

double BackgroundGas::thermalSpeed() const {
  return std::sqrt(constants::boltzmann_constant * temperature / species.mass);
}

} // namespace mfpic
