#pragma once

#include <libmfpic/CollisionProcess.hpp>

namespace mfpic {

/**
 * @brief Elastic collision that scatters isotropically in the center-of-mass frame.
 *
 * The center-of-mass velocity and the magnitude of the relative velocity are unchanged, so the pair's momentum and
 * kinetic energy are conserved exactly; the direction of the relative velocity is drawn uniformly on the unit sphere.
 * No particles are created.
 */
class IsotropicElasticProcess : public CollisionProcess {
public:
  std::vector<CollisionParticle> scatter(CollisionParticle& first, CollisionParticle& second,
    RandomNumberGenerator& generator) const override;
};

} // namespace mfpic
