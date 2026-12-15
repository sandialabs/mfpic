#include <libmfpic/ConstantDirichletBoundaryCondition.hpp>
#include <libmfpic/DirichletBoundaryConditionsFactory.hpp>
#include <libmfpic/Errors.hpp>
#include <libmfpic/ParseHelpers.hpp>
#include <libmfpic/SinusoidalDirichletBoundaryCondition.hpp>

#include <yaml-cpp/yaml.h>

namespace mfpic {

namespace {

std::shared_ptr<const DirichletBoundaryCondition> buildDirichletBoundaryConditionFromYAML(const YAML::Node& field_bc) {
  const bool has_value = static_cast<bool>(field_bc["Value"]);
  const bool has_sinusoidal = static_cast<bool>(field_bc["Sinusoidal"]);
  if (has_value == has_sinusoidal) {
    errorWithUserMessage(formatParseMessage(field_bc,
      "A field boundary condition needs exactly one of Value or Sinusoidal!"));
  }

  if (has_sinusoidal) {
    const YAML::Node& sinusoidal_node = field_bc["Sinusoidal"];
    const double amplitude = parseRequiredDouble(sinusoidal_node, "Amplitude");
    const double frequency = parseRequiredPositiveDouble(sinusoidal_node, "Frequency");
    return std::make_shared<SinusoidalDirichletBoundaryCondition>(amplitude, frequency);
  }
  else {
    return std::make_shared<ConstantDirichletBoundaryCondition>(field_bc["Value"].as<double>());
  }
}

} // namespace

BoundaryAttributeToDirichletBoundaryCondition buildBoundaryAttributeToDirichletBoundaryConditionFromYAML(
  const YAML::Node& field_bcs,
  const int mesh_dimension)
{
  assert(field_bcs.IsSequence() or field_bcs.IsNull() or not field_bcs.IsDefined());

  BoundaryAttributeToDirichletBoundaryCondition boundary_attribute_to_dirichlet_boundary_condition;
  for (const YAML::Node& field_bc : field_bcs) {
    const int boundary_attribute = parseBoundaryAttribute(field_bc, mesh_dimension);
    boundary_attribute_to_dirichlet_boundary_condition[boundary_attribute] = buildDirichletBoundaryConditionFromYAML(field_bc);
  }

  return boundary_attribute_to_dirichlet_boundary_condition;
}

}
