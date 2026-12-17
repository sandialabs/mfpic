#include <libmfpic/BuildCollisionProcessFromYaml.hpp>
#include <libmfpic/IsotropicElasticProcess.hpp>

#include <gtest/gtest.h>
#include <yaml-cpp/yaml.h>

namespace {

using namespace mfpic;

const std::unordered_map<std::string, Species> species_map{{"electron", Species{.charge = -1.0, .mass = 1.0}}};

TEST(BuildCollisionProcessFromYaml, IsotropicElasticTypeBuildsIsotropicElasticProcess) {
  const std::shared_ptr<const CollisionProcess> process =
    buildCollisionProcessFromYaml(YAML::Load("{Type: Isotropic Elastic}"), species_map);

  EXPECT_NE(dynamic_cast<const IsotropicElasticProcess*>(process.get()), nullptr);
}

TEST(BuildCollisionProcessFromYaml, MissingOrUnknownTypeErrorsOut) {
  EXPECT_THROW(buildCollisionProcessFromYaml(YAML::Load("{Cross Section: {}}"), species_map), std::logic_error);
  EXPECT_THROW(buildCollisionProcessFromYaml(YAML::Load("{Type: Ionization}"), species_map), std::logic_error);
}

} // namespace
