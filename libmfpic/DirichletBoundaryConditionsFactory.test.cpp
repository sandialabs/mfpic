#include <libmfpic/ConstantDirichletBoundaryCondition.hpp>
#include <libmfpic/DirichletBoundaryConditionsFactory.hpp>
#include <libmfpic/MeshUtilities.hpp>
#include <libmfpic/SinusoidalDirichletBoundaryCondition.hpp>

#include <mfem/mfem.hpp>

#include <yaml-cpp/yaml.h>

#include <gtest/gtest.h>

namespace {

using namespace mfpic;

constexpr int MESH_DIMENSION_ONE_D = 1;

double constantValueOn(const BoundaryAttributeToDirichletBoundaryCondition& boundary_values, int boundary_attribute) {
  return dynamic_cast<const ConstantDirichletBoundaryCondition&>(*boundary_values.at(boundary_attribute)).value();
}

const SinusoidalDirichletBoundaryCondition& sinusoidOn(
  const BoundaryAttributeToDirichletBoundaryCondition& boundary_values,
  int boundary_attribute)
{
  return dynamic_cast<const SinusoidalDirichletBoundaryCondition&>(*boundary_values.at(boundary_attribute));
}

BoundaryAttributeToDirichletBoundaryCondition buildFromString(const std::string& fields_string) {
  const YAML::Node fields = YAML::Load(fields_string);
  return buildBoundaryAttributeToDirichletBoundaryConditionFromYAML(fields["Boundary Conditions"], MESH_DIMENSION_ONE_D);
}

TEST(DirichletBoundaryConditionsFactory, NoFieldsGivesEmptyBoundaryAttributeToDirichletValueMap) {
  std::string main_string("");

  YAML::Node main = YAML::Load(main_string);
  YAML::Node fields = main["Fields"];
  YAML::Node field_bcs = fields["Boundary Conditions"];

  BoundaryAttributeToDirichletBoundaryCondition boundary_attribute_to_dirichlet_value = buildBoundaryAttributeToDirichletBoundaryConditionFromYAML(
    field_bcs, MESH_DIMENSION_ONE_D);

  EXPECT_TRUE(boundary_attribute_to_dirichlet_value.empty());
}

TEST(DirichletBoundaryConditionsFactory, NoBoundaryConditionsGivesEmptyBoundaryAttributeToDirichletValueMap) {
  std::string main_string("Fields:");

  YAML::Node main = YAML::Load(main_string);
  YAML::Node fields = main["Fields"];
  YAML::Node field_bcs = fields["Boundary Conditions"];

  BoundaryAttributeToDirichletBoundaryCondition boundary_attribute_to_dirichlet_value = buildBoundaryAttributeToDirichletBoundaryConditionFromYAML(
    field_bcs, MESH_DIMENSION_ONE_D);

  EXPECT_TRUE(boundary_attribute_to_dirichlet_value.empty());
}

TEST(DirichletBoundaryConditionsFactory, EmptyBoundaryConditionsGivesEmptyBoundaryAttributeToDirichletValueMap) {
  std::string fields_string("Boundary Conditions:");

  YAML::Node fields = YAML::Load(fields_string);
  YAML::Node field_bcs = fields["Boundary Conditions"];

  BoundaryAttributeToDirichletBoundaryCondition boundary_attribute_to_dirichlet_value = buildBoundaryAttributeToDirichletBoundaryConditionFromYAML(
    field_bcs, MESH_DIMENSION_ONE_D);

  EXPECT_TRUE(boundary_attribute_to_dirichlet_value.empty());
}

TEST(DirichletBoundaryConditionsFactory, SpecifyingBCsWithSideNamesGiveCorrectBoundaryAttributeToDirichletValueMap) {
  constexpr double left_dirichlet_value = 1.2;
  constexpr double right_dirichlet_value = 2.1;
  std::string fields_string(
    "Boundary Conditions:\n"
    "  - Side: left\n"
    "    Value: " + std::to_string(left_dirichlet_value) + "\n"
    "  - Side: right\n"
    "    Value: " + std::to_string(right_dirichlet_value) + "\n"
  );

  YAML::Node fields = YAML::Load(fields_string);
  YAML::Node field_bcs = fields["Boundary Conditions"];

  BoundaryAttributeToDirichletBoundaryCondition boundary_attribute_to_dirichlet_value = buildBoundaryAttributeToDirichletBoundaryConditionFromYAML(
    field_bcs, MESH_DIMENSION_ONE_D);

  EXPECT_EQ(2, boundary_attribute_to_dirichlet_value.size());

  std::unordered_map<std::string, int> side_name_to_boundary_attribute = getSideNameToBoundaryAttributeForInlineMeshes(
    MESH_DIMENSION_ONE_D);

  const int left_boundary_attribute = side_name_to_boundary_attribute["left"];
  EXPECT_TRUE(boundary_attribute_to_dirichlet_value.contains(left_boundary_attribute));
  EXPECT_DOUBLE_EQ(constantValueOn(boundary_attribute_to_dirichlet_value, left_boundary_attribute), left_dirichlet_value);

  const int right_boundary_attribute = side_name_to_boundary_attribute["right"];
  EXPECT_TRUE(boundary_attribute_to_dirichlet_value.contains(right_boundary_attribute));
  EXPECT_DOUBLE_EQ(constantValueOn(boundary_attribute_to_dirichlet_value, right_boundary_attribute), right_dirichlet_value);
}

TEST(DirichletBoundaryConditionsFactory, SpecifyingBCsWithAttributesGiveCorrectBoundaryAttributeToDirichletValueMap) {
  constexpr double dirichlet_value_2 = 1.2;
  constexpr double dirichlet_value_3 = 2.1;
  std::string fields_string(
    "Boundary Conditions:\n"
    "  - Side: 2\n"
    "    Value: " + std::to_string(dirichlet_value_2) + "\n"
    "  - Side: 3\n"
    "    Value: " + std::to_string(dirichlet_value_3) + "\n"
  );

  YAML::Node fields = YAML::Load(fields_string);
  YAML::Node field_bcs = fields["Boundary Conditions"];

  BoundaryAttributeToDirichletBoundaryCondition boundary_attribute_to_dirichlet_value = buildBoundaryAttributeToDirichletBoundaryConditionFromYAML(
    field_bcs, MESH_DIMENSION_ONE_D);

  EXPECT_EQ(2, boundary_attribute_to_dirichlet_value.size());

  EXPECT_TRUE(boundary_attribute_to_dirichlet_value.contains(2));
  EXPECT_DOUBLE_EQ(constantValueOn(boundary_attribute_to_dirichlet_value, 2), dirichlet_value_2);

  EXPECT_TRUE(boundary_attribute_to_dirichlet_value.contains(3));
  EXPECT_DOUBLE_EQ(constantValueOn(boundary_attribute_to_dirichlet_value, 3), dirichlet_value_3);
}

TEST(DirichletBoundaryConditionsFactory, SinusoidalBlockGivesSinusoidalBoundaryCondition) {
  const BoundaryAttributeToDirichletBoundaryCondition boundary_conditions = buildFromString(
    "Boundary Conditions:\n"
    "  - Side: left\n"
    "    Sinusoidal:\n"
    "      Amplitude: 450.0\n"
    "      Frequency: 13.56e6\n"
  );

  const int left_boundary_attribute = getSideNameToBoundaryAttributeForInlineMeshes(MESH_DIMENSION_ONE_D).at("left");
  const SinusoidalDirichletBoundaryCondition expected(450.0, 13.56e6);
  for (const double time : {0.0, 1.0e-8, 3.3e-8}) {
    EXPECT_DOUBLE_EQ(sinusoidOn(boundary_conditions, left_boundary_attribute).value(time), expected.value(time));
  }
}

TEST(DirichletBoundaryConditionsFactory, InvalidBoundaryConditionsErrorOut) {
  EXPECT_THROW(buildFromString("Boundary Conditions:\n  - Side: left\n"), std::logic_error);
  EXPECT_THROW(buildFromString(
    "Boundary Conditions:\n  - Side: left\n    Value: 1.0\n    Sinusoidal: {Amplitude: 1.0, Frequency: 1.0}\n"),
    std::logic_error);
  EXPECT_THROW(buildFromString("Boundary Conditions:\n  - Side: left\n    Sinusoidal: {Frequency: 1.0}\n"),
    std::logic_error);
  EXPECT_THROW(buildFromString("Boundary Conditions:\n  - Side: left\n    Sinusoidal: {Amplitude: 1.0}\n"),
    std::logic_error);
  EXPECT_THROW(buildFromString(
    "Boundary Conditions:\n  - Side: left\n    Sinusoidal: {Amplitude: 1.0, Frequency: -1.0}\n"),
    std::logic_error);
}

}
