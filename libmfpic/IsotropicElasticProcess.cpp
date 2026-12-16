#include <libmfpic/IsotropicElasticProcess.hpp>

#include <cassert>
#include <cmath>
#include <numbers>
#include <random>

namespace mfpic {

namespace {

mfem::Vector generateIsotropicUnitVector(RandomNumberGenerator& generator) {
  std::uniform_real_distribution<double> cosine_altitude_distribution(-1.0, 1.0);
  std::uniform_real_distribution<double> azimuth_distribution(0.0, 2.0 * std::numbers::pi);
  const double cosine_altitude = cosine_altitude_distribution(generator);
  const double sine_altitude = std::sqrt(1.0 - cosine_altitude * cosine_altitude);
  const double azimuth = azimuth_distribution(generator);
  return mfem::Vector({sine_altitude * std::cos(azimuth), sine_altitude * std::sin(azimuth), cosine_altitude});
}

} // namespace

std::vector<CollisionParticle> IsotropicElasticProcess::scatter(
  CollisionParticle& first,
  CollisionParticle& second,
  RandomNumberGenerator& generator
) const {
  assert(first.velocity.Size() == 3 and second.velocity.Size() == 3);
  const double first_mass = first.species.mass;
  const double second_mass = second.species.mass;
  assert(first_mass > 0.0 and second_mass > 0.0);

  const double total_mass = first_mass + second_mass;
  mfem::Vector center_of_mass_velocity(3);
  add(first_mass / total_mass, first.velocity, second_mass / total_mass, second.velocity, center_of_mass_velocity);

  mfem::Vector relative_velocity(3);
  subtract(first.velocity, second.velocity, relative_velocity);
  const double relative_speed = relative_velocity.Norml2();

  const mfem::Vector scattered_direction = generateIsotropicUnitVector(generator);
  add(center_of_mass_velocity, second_mass / total_mass * relative_speed, scattered_direction, first.velocity);
  add(center_of_mass_velocity, -first_mass / total_mass * relative_speed, scattered_direction, second.velocity);
  return {};
}

} // namespace mfpic
