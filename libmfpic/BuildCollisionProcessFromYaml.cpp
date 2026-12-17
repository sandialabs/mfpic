#include <libmfpic/BuildCollisionProcessFromYaml.hpp>
#include <libmfpic/Errors.hpp>
#include <libmfpic/IsotropicElasticProcess.hpp>

#include <yaml-cpp/yaml.h>

#include <array>
#include <functional>
#include <string_view>

namespace mfpic {

namespace {

std::shared_ptr<const CollisionProcess> buildIsotropicElasticProcessFromYaml(
  const YAML::Node& /*process_node*/,
  const std::unordered_map<std::string, Species>& /*species_map*/)
{
  return std::make_shared<IsotropicElasticProcess>();
}

struct CollisionProcessType {
  std::string_view name;
  std::function<std::shared_ptr<const CollisionProcess>(
    const YAML::Node& process_node,
    const std::unordered_map<std::string, Species>& species_map)> build;
};

const std::array collision_process_types{
  CollisionProcessType{"Isotropic Elastic", buildIsotropicElasticProcessFromYaml},
};

std::string listCollisionProcessTypes() {
  std::string names;
  for (const CollisionProcessType& type : collision_process_types) {
    names += (names.empty() ? "" : ", ") + std::string(type.name);
  }
  return names;
}

} // namespace

std::shared_ptr<const CollisionProcess> buildCollisionProcessFromYaml(
  const YAML::Node& process_node,
  const std::unordered_map<std::string, Species>& species_map)
{
  if (not process_node["Type"]) {
    errorWithUserMessage(formatParseMessage(process_node, "Type is required for a collision process!"));
  }
  const std::string type_name = process_node["Type"].as<std::string>();
  for (const CollisionProcessType& type : collision_process_types) {
    if (type.name == type_name) return type.build(process_node, species_map);
  }
  errorWithUserMessage(formatParseMessage(process_node["Type"],
    "Unrecognized collision process Type \"" + type_name + "\"! Options are: " + listCollisionProcessTypes() + "."));
}

} // namespace mfpic
