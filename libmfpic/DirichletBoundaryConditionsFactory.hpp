#pragma once

#include <libmfpic/DirichletBoundaryConditions.hpp>

namespace YAML {
class Node;
}

namespace mfpic {

/**
 * @brief Build the map to construct dirichlet boundary conditions from input yaml
 *
 * @param fields_bcs - yaml specifying boundary conditions, should be empty or a sequence, each item in sequence should be a map
 *  with entries Side and either Value or a map specifying parameters for a non-constant boundary condition
 * @param mesh_dimension - dimension of inline mesh
 * @return map from boundary attribute to dirichlet boundary condition, input to DirichletBoundaryConditions
 */
BoundaryAttributeToDirichletBoundaryCondition buildBoundaryAttributeToDirichletBoundaryConditionFromYAML(
  const YAML::Node& fields_bcs,
  const int mesh_dimension);

}