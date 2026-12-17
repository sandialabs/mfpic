#pragma once

#include <libmfpic/CollisionProcess.hpp>
#include <libmfpic/CrossSection.hpp>

#include <memory>

namespace mfpic {

/// A collision process together with the cross section that sets how often it happens.
struct CollisionChannel {
  std::shared_ptr<const CrossSection> cross_section;
  std::shared_ptr<const CollisionProcess> process;
};

} // namespace mfpic
