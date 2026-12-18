#include <libmfpic/BGKRelaxationOperations.hpp>
#include <libmfpic/BuildCollisionOperationsFromYaml.hpp>
#include <libmfpic/Errors.hpp>
#include <libmfpic/ParseHelpers.hpp>

namespace mfpic {

std::vector<std::unique_ptr<CollisionOperations>> buildCollisionOperationsFromYaml(
  const YAML::Node& collisions_nodes,
  const std::unordered_map<std::string, Species>& species_map
) {
  std::vector<std::unique_ptr<CollisionOperations>> collision_operations;
  if (collisions_nodes.IsSequence()) {
    for (const YAML::Node& collisions_node : collisions_nodes) {
      if (collisions_node["BGK Relaxation"]) {
        const YAML::Node bgk_relaxation_node = collisions_node["BGK Relaxation"];

        const double collision_frequency = parseRequiredPositiveDouble(bgk_relaxation_node, "Collision Frequency");
        const std::string species_name = parseSpeciesName(bgk_relaxation_node["Species"], species_map);

        auto distribution_function_update = BGKRelaxationOperations::DistributionFunctionUpdate::Reset;
        const YAML::Node distribution_function_update_node = bgk_relaxation_node["Distribution Function Update"];
        if (distribution_function_update_node) {
          const std::string update = distribution_function_update_node.as<std::string>();
          if (update == "Reset") {
            distribution_function_update = BGKRelaxationOperations::DistributionFunctionUpdate::Reset;
          } else if (update == "Likelihood Ratio") {
            distribution_function_update = BGKRelaxationOperations::DistributionFunctionUpdate::LikelihoodRatio;
          } else if (update == "Smoothed Weight") {
            distribution_function_update = BGKRelaxationOperations::DistributionFunctionUpdate::SmoothedWeight;
          } else {
            errorWithUserMessage(formatParseMessage(distribution_function_update_node,
              "Unknown Distribution Function Update \"" + update +
              "\". Must be \"Reset\", \"Likelihood Ratio\", or \"Smoothed Weight\"."));
          }
        }

        int smoother_bins = 3;
        const YAML::Node smoother_bins_node = bgk_relaxation_node["Smoother Bins"];
        if (smoother_bins_node) {
          if (distribution_function_update != BGKRelaxationOperations::DistributionFunctionUpdate::SmoothedWeight) {
            errorWithUserMessage(formatParseMessage(smoother_bins_node,
              "Smoother Bins is only allowed with Distribution Function Update: Smoothed Weight!"));
          }
          smoother_bins = smoother_bins_node.as<int>();
          if (smoother_bins < 1) {
            errorWithUserMessage(formatParseMessage(smoother_bins_node, "Smoother Bins must be positive!"));
          }
        }

        collision_operations.push_back(std::make_unique<BGKRelaxationOperations>(
          collision_frequency,
          species_map.at(species_name),
          distribution_function_update,
          smoother_bins
        ));
      }
      else {
        errorWithUserMessage(formatParseMessage(collisions_node, "Unrecognized collision type!"));
      }
    }
  }

  return collision_operations;
}

} // namespace mfpic
