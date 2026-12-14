#include <libmfpic/ConstantDirichletBoundaryCondition.hpp>
#include <libmfpic/Discretization.hpp>
#include <libmfpic/MeshUtilities.hpp>

#include <mfem/mfem.hpp>

#include <gtest/gtest.h>

namespace {

using namespace mfpic;

TEST(ConstantDirichletBoundaryCondition, SetsOnlyMarkedBoundaryToValueAtAnyTime) {
  constexpr int num_elems = 10;
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian1D(num_elems);
  constexpr int hgrad_order = 1;
  Discretization discretization(&mesh, hgrad_order);

  const int left_boundary_attribute = getSideNameToBoundaryAttributeForInlineMeshes(mesh.Dimension()).at("left");
  mfem::Array<int> left_boundary_marker(mesh.bdr_attributes.Max());
  left_boundary_marker = false;
  left_boundary_marker[left_boundary_attribute - 1] = true;
  mfem::Array<int> left_dof_indices;
  discretization.getFeSpace().GetEssentialTrueDofs(left_boundary_marker, left_dof_indices);
  ASSERT_EQ(left_dof_indices.Size(), 1);

  constexpr double value = 4.3;
  const ConstantDirichletBoundaryCondition boundary_condition(value);
  EXPECT_EQ(boundary_condition.value(), value);

  for (const double time : {0.0, 1.0e-6, 12.0}) {
    mfem::GridFunction potential(&discretization.getFeSpace());
    constexpr double initial_value = 5.6;
    potential = initial_value;

    boundary_condition.apply(potential, left_boundary_marker, time);

    for (int dof_index = 0; dof_index < potential.Size(); ++dof_index) {
      EXPECT_EQ(potential[dof_index], dof_index == left_dof_indices[0] ? value : initial_value);
    }
  }
}

} // namespace
