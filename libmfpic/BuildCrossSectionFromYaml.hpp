#pragma once

#include <libmfpic/CrossSection.hpp>

#include <memory>

namespace YAML {
class Node;
}

namespace mfpic {

/**
 * @brief Build a cross section from a ``Cross Section`` block of the input deck.
 *
 * @throws If the block is missing or invalid, or its ``Type`` is unknown.
 *
 * @param[in] cross_section_node YAML map describing the cross section.
 *
 * @returns The cross section.
 */
std::shared_ptr<const CrossSection> buildCrossSectionFromYaml(const YAML::Node& cross_section_node);

} // namespace mfpic
