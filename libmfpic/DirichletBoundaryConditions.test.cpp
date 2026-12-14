#include <libmfpic/ConstantDirichletBoundaryCondition.hpp>
#include <libmfpic/DirichletBoundaryConditions.hpp>
#include <libmfpic/Discretization.hpp>
#include <libmfpic/MeshFactory.hpp>
#include <libmfpic/MeshUtilities.hpp>

#include <gtest/gtest.h>
#include <mfem/mfem.hpp>

namespace {

using namespace mfpic;

class BoundaryConditionEqualsTime : public DirichletBoundaryCondition {
public:
  void apply(mfem::GridFunction& solution, const mfem::Array<int>& boundary_attribute_marker, double time) const override {
    mfem::ConstantCoefficient time_coefficient(time);
    solution.ProjectBdrCoefficient(time_coefficient, boundary_attribute_marker);
  }
};

int getIndexOfNodeThatContainsDof(const int dof_index, const mfem::Mesh& mesh, const Discretization& discretization) {
  int index_of_node_that_contains_dof = -1;
  const int num_vertices = mesh.GetNV();
  for (int i_vertex = 0; i_vertex < num_vertices; ++i_vertex) {
    mfem::Array<int> indices_of_dofs_on_vertex;
    discretization.getFeSpace().GetVertexDofs(i_vertex, indices_of_dofs_on_vertex);
    if (indices_of_dofs_on_vertex[0] == dof_index) {
      index_of_node_that_contains_dof = i_vertex;
      break;
    }
  }
  return index_of_node_that_contains_dof;
}

double getDofLocation(const int dof_index, const mfem::Mesh& mesh, const Discretization& discretization) {
  const int index_of_node_that_contains_dof = getIndexOfNodeThatContainsDof(dof_index, mesh, discretization);
  const double* vertex_position = mesh.GetVertex(index_of_node_that_contains_dof);
  return vertex_position[0];
}

TEST(DirichletBoundaryConditions, SettingLeftBoundaryAsDirichletSelectsCorrectDofIndex) {
  constexpr int num_elems = 10;
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian1D(num_elems);

  constexpr int hgrad_order = 1;
  Discretization discretization(&mesh, hgrad_order);

  std::unordered_map<std::string, int> side_name_to_boundary_attribute = getSideNameToBoundaryAttributeForInlineMeshes(
    mesh.Dimension());
  const int left_boundary_attribute = side_name_to_boundary_attribute["left"];
  BoundaryAttributeToDirichletBoundaryCondition boundary_attribute_to_dirichlet_value{{left_boundary_attribute, std::make_shared<ConstantDirichletBoundaryCondition>(0.)}};
  DirichletBoundaryConditions constant_dirichlet_bcs(boundary_attribute_to_dirichlet_value, discretization);

  mfem::Array<int> dirichlet_boundary_dof_indices = constant_dirichlet_bcs.getDirichletBoundaryDofIndices();
  EXPECT_EQ(dirichlet_boundary_dof_indices.Size(), 1);

  const int i_dirichlet_dof = dirichlet_boundary_dof_indices[0];

  const double dof_location = getDofLocation(i_dirichlet_dof, mesh, discretization);
  EXPECT_DOUBLE_EQ(dof_location, 0.);
}

TEST(DirichletBoundaryConditions, SettingRightBoundaryAsDirichletSelectsCorrectDofIndex) {
  constexpr int num_elems = 10;
  constexpr double length = 1.2;
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian1D(num_elems, length);

  constexpr int hgrad_order = 1;
  Discretization discretization(&mesh, hgrad_order);

  std::unordered_map<std::string, int> side_name_to_boundary_attribute = getSideNameToBoundaryAttributeForInlineMeshes(
    mesh.Dimension());
  const int right_boundary_attribute = side_name_to_boundary_attribute["right"];

  BoundaryAttributeToDirichletBoundaryCondition boundary_attribute_to_dirichlet_value{{right_boundary_attribute, std::make_shared<ConstantDirichletBoundaryCondition>(0.)}};
  DirichletBoundaryConditions constant_dirichlet_bcs(boundary_attribute_to_dirichlet_value, discretization);

  mfem::Array<int> dirichlet_boundary_dof_indices = constant_dirichlet_bcs.getDirichletBoundaryDofIndices();
  EXPECT_EQ(dirichlet_boundary_dof_indices.Size(), 1);

  const int i_dirichlet_dof = dirichlet_boundary_dof_indices[0];
  const double dof_location = getDofLocation(i_dirichlet_dof, mesh, discretization);
  EXPECT_DOUBLE_EQ(dof_location, length);
}

TEST(DirichletBoundaryConditions, SettingBothBoundariesAsDirichletSelectsCorrectDofIndices) {
  constexpr int num_elems = 10;
  constexpr double length = 1.5;
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian1D(num_elems, length);

  constexpr int hgrad_order = 1;
  Discretization discretization(&mesh, hgrad_order);

  std::unordered_map<std::string, int> side_name_to_boundary_attribute = getSideNameToBoundaryAttributeForInlineMeshes(
    mesh.Dimension());
  const int left_boundary_attribute = side_name_to_boundary_attribute["left"];
  const int right_boundary_attribute = side_name_to_boundary_attribute["right"];

  BoundaryAttributeToDirichletBoundaryCondition boundary_attribute_to_dirichlet_value{
    {left_boundary_attribute, std::make_shared<ConstantDirichletBoundaryCondition>(0.)},
    {right_boundary_attribute, std::make_shared<ConstantDirichletBoundaryCondition>(0.)}};
  DirichletBoundaryConditions constant_dirichlet_bcs(boundary_attribute_to_dirichlet_value, discretization);

  mfem::Array<int> dirichlet_boundary_dof_indices = constant_dirichlet_bcs.getDirichletBoundaryDofIndices();
  EXPECT_EQ(dirichlet_boundary_dof_indices.Size(), 2);

  const int i_dirichlet_dof = dirichlet_boundary_dof_indices[0];
  const int j_dirichlet_dof = dirichlet_boundary_dof_indices[1];
  const double i_dof_location = getDofLocation(i_dirichlet_dof, mesh, discretization);
  const double j_dof_location = getDofLocation(j_dirichlet_dof, mesh, discretization);
  if (i_dof_location == 0.) {
    EXPECT_DOUBLE_EQ(j_dof_location, length);
  } else {
    EXPECT_DOUBLE_EQ(j_dof_location, 0.);
    EXPECT_DOUBLE_EQ(i_dof_location, length);
  }
}

TEST(DirichletBoundaryConditions, ApplyingBoundaryConditionGivesCorrectValueAtNode) {
  constexpr int num_elems = 10;
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian1D(num_elems);

  constexpr int hgrad_order = 1;
  Discretization discretization(&mesh, hgrad_order);

  constexpr double left_value = 4.3;
  std::unordered_map<std::string, int> side_name_to_boundary_attribute = getSideNameToBoundaryAttributeForInlineMeshes(
    mesh.Dimension());
  const int left_boundary_attribute = side_name_to_boundary_attribute["left"];

  BoundaryAttributeToDirichletBoundaryCondition boundary_attribute_to_dirichlet_value{{left_boundary_attribute, std::make_shared<ConstantDirichletBoundaryCondition>(left_value)}};
  DirichletBoundaryConditions constant_dirichlet_bcs(boundary_attribute_to_dirichlet_value, discretization);

  mfem::GridFunction potential(&discretization.getFeSpace());
  constexpr double initial_value = 5.6;
  potential = initial_value;

  constant_dirichlet_bcs.applyBoundaryConditions(potential, 0.0);

  mfem::Array<int> dirichlet_dof_indices = constant_dirichlet_bcs.getDirichletBoundaryDofIndices();
  const int i_dof_dirichlet = dirichlet_dof_indices[0];

  for (int i_dof = 0; i_dof < potential.Size(); ++i_dof) {
    if (i_dof == i_dof_dirichlet) {
      EXPECT_DOUBLE_EQ(left_value, potential[i_dof]);
    } else {
      EXPECT_DOUBLE_EQ(initial_value, potential[i_dof]);
    }
  }

  mfem::Vector potential_nodal_values;
  potential.GetNodalValues(potential_nodal_values);

  const int i_node = getIndexOfNodeThatContainsDof(i_dof_dirichlet, mesh, discretization);
  EXPECT_DOUBLE_EQ(left_value, potential_nodal_values[i_node]);
}

TEST(DirichletBoundaryConditions, AppliesEachAttributesOwnBoundaryConditionAtGivenTime) {
  constexpr int num_elems = 10;
  constexpr double length = 1.0;
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian1D(num_elems, length);
  constexpr int hgrad_order = 1;
  Discretization discretization(&mesh, hgrad_order);

  std::unordered_map<std::string, int> side_name_to_boundary_attribute = getSideNameToBoundaryAttributeForInlineMeshes(
    mesh.Dimension());
  constexpr double right_value = -1.5;
  BoundaryAttributeToDirichletBoundaryCondition boundary_attribute_to_dirichlet_value{
    {side_name_to_boundary_attribute["left"], std::make_shared<BoundaryConditionEqualsTime>()},
    {side_name_to_boundary_attribute["right"], std::make_shared<ConstantDirichletBoundaryCondition>(right_value)}};
  DirichletBoundaryConditions dirichlet_bcs(boundary_attribute_to_dirichlet_value, discretization);

  mfem::GridFunction potential(&discretization.getFeSpace());
  potential = 0.0;
  constexpr double time = 7.25;
  dirichlet_bcs.applyBoundaryConditions(potential, time);

  const mfem::Array<int> dirichlet_dof_indices = dirichlet_bcs.getDirichletBoundaryDofIndices();
  ASSERT_EQ(dirichlet_dof_indices.Size(), 2);
  for (const int dof_index : dirichlet_dof_indices) {
    const double expected_value = getDofLocation(dof_index, mesh, discretization) == 0.0 ? time : right_value;
    EXPECT_DOUBLE_EQ(potential[dof_index], expected_value);
  }
}

TEST(DirichletBoundaryConditions, BoundaryAttributeNotInMeshErrorsOut) {
  constexpr int num_elems = 10;
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian1D(num_elems);
  constexpr int hgrad_order = 1;
  Discretization discretization(&mesh, hgrad_order);

  const int missing_boundary_attribute = mesh.bdr_attributes.Max() + 1;
  BoundaryAttributeToDirichletBoundaryCondition boundary_attribute_to_dirichlet_value{
    {missing_boundary_attribute, std::make_shared<ConstantDirichletBoundaryCondition>(0.0)}};

  EXPECT_THROW(DirichletBoundaryConditions(boundary_attribute_to_dirichlet_value, discretization), std::logic_error);
}

TEST(DirichletBoundaryConditions, NoConditionsPinsFirstDofAndRequiresRHSCompatibility) {
  constexpr int num_elems = 15;
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian1D(num_elems);
  constexpr int hgrad_order = 1;
  Discretization discretization(&mesh, hgrad_order);

  const DirichletBoundaryConditions pinning(BoundaryAttributeToDirichletBoundaryCondition{}, discretization);

  const mfem::Array<int> dirichlet_dof_indices = pinning.getDirichletBoundaryDofIndices();
  ASSERT_EQ(dirichlet_dof_indices.Size(), 1);
  EXPECT_EQ(dirichlet_dof_indices[0], 0);
  EXPECT_TRUE(pinning.requiresRHSCompatibility());
}

TEST(DirichletBoundaryConditions, NoConditionsSetsOnlyPinnedDofToZero) {
  constexpr int num_elems = 15;
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian1D(num_elems);
  constexpr int hgrad_order = 1;
  Discretization discretization(&mesh, hgrad_order);
  const DirichletBoundaryConditions pinning(BoundaryAttributeToDirichletBoundaryCondition{}, discretization);

  mfem::GridFunction solution(&discretization.getFeSpace());
  constexpr double initial_value = 1.3;
  solution = initial_value;

  pinning.applyBoundaryConditions(solution, 0.0);

  for (int dof_index = 0; dof_index < solution.Size(); ++dof_index) {
    const double expected_value = dof_index == 0 ? 0.0 : initial_value;
    EXPECT_DOUBLE_EQ(expected_value, solution[dof_index]);
  }
}

TEST(DirichletBoundaryConditions, NoConditionsOnPeriodicMeshSetsUpPinning) {
  MeshParameters mesh_parameters{
    .mesh_type = "line",
    .lengths = {1.},
    .num_elements = {8},
    .periodic_dims = {0}};
  mfem::Mesh mesh = buildMesh(mesh_parameters);
  constexpr int hgrad_order = 1;
  Discretization discretization(&mesh, hgrad_order);

  const DirichletBoundaryConditions pinning(BoundaryAttributeToDirichletBoundaryCondition{}, discretization);

  EXPECT_EQ(pinning.getDirichletBoundaryDofIndices().Size(), 1);
  EXPECT_TRUE(pinning.requiresRHSCompatibility());
}

TEST(DirichletBoundaryConditions, ConditionsDoNotRequireRHSCompatibility) {
  constexpr int num_elems = 10;
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian1D(num_elems);
  constexpr int hgrad_order = 1;
  Discretization discretization(&mesh, hgrad_order);
  const BoundaryAttributeToDirichletBoundaryCondition boundary_attribute_to_dirichlet_value{
    {1, std::make_shared<ConstantDirichletBoundaryCondition>(0.0)}};

  const DirichletBoundaryConditions dirichlet_bcs(boundary_attribute_to_dirichlet_value, discretization);

  EXPECT_FALSE(dirichlet_bcs.requiresRHSCompatibility());
}

}
