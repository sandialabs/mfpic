#pragma once

#include <libmfpic/RandomNumberGenerator.hpp>
#include <libmfpic/Species.hpp>

#include <mfem/mfem.hpp>

#include <vector>

namespace mfpic {

///A particle taking part in a collision: one of a colliding pair, or a particle the collision creates.
struct CollisionParticle {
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
  virtual std::vector<CollisionParticle> scatter(
    CollisionParticle& first,
    CollisionParticle& second,
    RandomNumberGenerator& generator
  ) const = 0;
};

} // namespace mfpic
