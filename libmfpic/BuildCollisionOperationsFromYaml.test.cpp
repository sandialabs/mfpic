#include <libmfpic/BGKRelaxationOperations.hpp>
#include <libmfpic/BuildCollisionOperationsFromYaml.hpp>

#include <gtest/gtest.h>

namespace {

using namespace mfpic;

const std::unordered_map<std::string, Species> species_map_with_electron = {
  {"electron", Species{.charge = 1.6e-19, .mass = 9.11e-31}},
};

TEST(BuildCollisionOperationsFromYaml, EmptyYAMLYieldsNoCollisionOperations) {
  std::vector<std::unique_ptr<CollisionOperations>> collision_operations = buildCollisionOperationsFromYaml(
    YAML::Node(),
    species_map_with_electron
  );

  ASSERT_TRUE(collision_operations.empty());
}

TEST(BuildCollisionOperationsFromYaml, OneCollisionOperationsCreatedWhenYAMLSequenceContainsOneObject) {
  const std::string yaml = R"(
- BGK Relaxation:
    Species: electron
    Collision Frequency: 0.1
  )";
  const YAML::Node collisions_nodes = YAML::Load(yaml);

  std::vector<std::unique_ptr<CollisionOperations>> collision_operations = buildCollisionOperationsFromYaml(
    collisions_nodes,
    species_map_with_electron
  );

  ASSERT_EQ(std::ssize(collision_operations), 1);
}

TEST(BuildCollisionOperationsFromYaml, TwoCollisionOperationsCreatedWhenYAMLSequenceContainsTwoObjects) {
  const std::string yaml = R"(
- BGK Relaxation:
    Species: electron
    Collision Frequency: 0.1
- BGK Relaxation:
    Species: electron
    Collision Frequency: 0.4
  )";
  const YAML::Node collisions_nodes = YAML::Load(yaml);

  std::vector<std::unique_ptr<CollisionOperations>> collision_operations = buildCollisionOperationsFromYaml(
    collisions_nodes,
    species_map_with_electron
  );

  ASSERT_EQ(std::ssize(collision_operations), 2);
}

TEST(BuildCollisionOperationsFromYaml, InvalidCollisionTypeErrorsOut) {
  const std::string yaml = R"(
- Invalid:
    Species: electron
    Collision Frequency: 0.1
  )";
  const YAML::Node collisions_nodes = YAML::Load(yaml);

  EXPECT_ANY_THROW(std::vector<std::unique_ptr<CollisionOperations>> collision_operations = buildCollisionOperationsFromYaml(
    collisions_nodes,
    species_map_with_electron
  ));
}

TEST(BuildCollisionOperationsFromYaml, InvalidSpeciesInBGKRelaxationErrorsOut) {
  const std::string yaml = R"(
- BGK Relaxation:
    Species: invalid
    Collision Frequency: 0.1
  )";
  const YAML::Node collisions_nodes = YAML::Load(yaml);

  EXPECT_ANY_THROW(std::vector<std::unique_ptr<CollisionOperations>> collision_operations = buildCollisionOperationsFromYaml(
    collisions_nodes,
    species_map_with_electron
  ));
}

TEST(BuildCollisionOperationsFromYaml, NegativeCollisionFrequencyInBGKRelaxationErrorsOut) {
  const std::string yaml = R"(
- BGK Relaxation:
    Species: electron
    Collision Frequency: -0.1
  )";
  const YAML::Node collisions_nodes = YAML::Load(yaml);

  EXPECT_ANY_THROW(std::vector<std::unique_ptr<CollisionOperations>> collision_operations = buildCollisionOperationsFromYaml(
    collisions_nodes,
    species_map_with_electron
  ));
}

TEST(BuildCollisionOperationsFromYaml, BGKRelaxationAcceptsEachDistributionFunctionUpdate) {
  for (const std::string update : {"Reset", "Likelihood Ratio", "Smoothed Weight"}) {
    const std::string yaml = R"(
- BGK Relaxation:
    Species: electron
    Collision Frequency: 0.1
    Distribution Function Update: )" + update;
    const YAML::Node collisions_nodes = YAML::Load(yaml);

    std::vector<std::unique_ptr<CollisionOperations>> collision_operations = buildCollisionOperationsFromYaml(
      collisions_nodes,
      species_map_with_electron
    );

    EXPECT_EQ(std::ssize(collision_operations), 1) << update;
  }
}

TEST(BuildCollisionOperationsFromYaml, BGKRelaxationAcceptsSmootherBinsWithSmoothedWeight) {
  const std::string yaml = R"(
- BGK Relaxation:
    Species: electron
    Collision Frequency: 0.1
    Distribution Function Update: Smoothed Weight
    Smoother Bins: 4
  )";
  const YAML::Node collisions_nodes = YAML::Load(yaml);

  EXPECT_EQ(std::ssize(buildCollisionOperationsFromYaml(collisions_nodes, species_map_with_electron)), 1);
}

TEST(BuildCollisionOperationsFromYaml, BGKRelaxationRejectsInvalidSmootherBins) {
  for (const std::string invalid : {
    "Distribution Function Update: Smoothed Weight\n    Smoother Bins: 0",
    "Distribution Function Update: Reset\n    Smoother Bins: 3",
    "Smoother Bins: 3"}) {
    const std::string yaml = R"(
- BGK Relaxation:
    Species: electron
    Collision Frequency: 0.1
    )" + invalid;
    const YAML::Node collisions_nodes = YAML::Load(yaml);

    EXPECT_ANY_THROW(buildCollisionOperationsFromYaml(collisions_nodes, species_map_with_electron)) << invalid;
  }
}

} // namespace
