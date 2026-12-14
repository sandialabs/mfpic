#include <libmfpic/ConstantDirichletBoundaryCondition.hpp>
#include <libmfpic/DirichletBoundaryConditionsFactory.hpp>
#include <libmfpic/ParseHelpers.hpp>

#include <yaml-cpp/yaml.h>

namespace mfpic {

BoundaryAttributeToDirichletBoundaryCondition buildBoundaryAttributeToDirichletBoundaryConditionFromYAML(
  const YAML::Node& field_bcs,
  const int mesh_dimension)
{
  assert(field_bcs.IsSequence() or field_bcs.IsNull() or not field_bcs.IsDefined());

  BoundaryAttributeToDirichletBoundaryCondition boundary_attribute_to_dirichlet_boundary_condition;
  for (const YAML::Node& field_bc : field_bcs) {
    const int boundary_attribute = parseBoundaryAttribute(field_bc, mesh_dimension);
    const double dirichlet_value = field_bc["Value"].as<double>();
    boundary_attribute_to_dirichlet_boundary_condition[boundary_attribute] =
      std::make_shared<ConstantDirichletBoundaryCondition>(dirichlet_value);
  }

  return boundary_attribute_to_dirichlet_boundary_condition;
}

}
