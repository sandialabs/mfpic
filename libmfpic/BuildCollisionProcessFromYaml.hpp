#pragma once

#include <libmfpic/CollisionProcess.hpp>
#include <libmfpic/Species.hpp>

#include <memory>
#include <string>
#include <unordered_map>

namespace YAML {
class Node;
}

namespace mfpic {

/**
 * @brief Build a collision process from a process block of the input deck.
 *
 * @throws If the block's ``Type`` is missing or unknown, or its parameters are invalid.
 *
 * @param[in] process_node YAML map describing the process.
 * @param[in] species_map  Map of species names to species definitions.
 *
 * @returns The collision process.
 */
std::shared_ptr<const CollisionProcess> buildCollisionProcessFromYaml(
  const YAML::Node& process_node,
  const std::unordered_map<std::string, Species>& species_map);

} // namespace mfpic
