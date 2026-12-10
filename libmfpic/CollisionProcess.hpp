#pragma once

#include <libmfpic/RandomNumberGenerator.hpp>
#include <libmfpic/Species.hpp>

#include <mfem/mfem.hpp>

#include <vector>

namespace mfpic {

/// One particle of a colliding pair: its velocity, updated in place by a collision, and its mass.
struct CollisionPartner {
  mfem::Vector& velocity;
  double mass;
};

/// A particle created by a collision, such as an ionization's secondary electron or ion.
struct CollisionProduct {
  Species species;
  mfem::Vector velocity;
};

/**
 * @brief Scattering law of a binary collision process.
 */
class CollisionProcess {
public:
  virtual ~CollisionProcess() = default;

  /**
   * @brief Scatter a colliding pair.
   *
   * @param[in,out] first     First particle of the pair; its velocity must have length 3.
   * @param[in,out] second    Second particle of the pair; its velocity must have length 3.
   * @param[in,out] generator Random number generator.
   *
   * @returns Particles created by the collision.
   */
  virtual std::vector<CollisionProduct> scatter(
    CollisionPartner first,
    CollisionPartner second,
    RandomNumberGenerator& generator
  ) const = 0;
};

} // namespace mfpic
