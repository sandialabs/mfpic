#include <libmfpic/Discretization.hpp>
#include <libmfpic/MeshUtilities.hpp>
#include <libmfpic/SinusoidalDirichletBoundaryCondition.hpp>

#include <gtest/gtest.h>
#include <mfem/mfem.hpp>

#include <cmath>
#include <numbers>

namespace {

using namespace mfpic;

constexpr double amplitude = 450.0;
constexpr double frequency = 13.56e6;
constexpr double period = 1.0 / frequency;

TEST(SinusoidalDirichletBoundaryCondition, StartsAtZeroAndPeaksAtQuarterPeriod) {
  const SinusoidalDirichletBoundaryCondition boundary_condition(amplitude, frequency);

  EXPECT_EQ(boundary_condition.value(0.0), 0.0);
  EXPECT_NEAR(boundary_condition.value(0.25 * period), amplitude, 1.0e-12 * amplitude);
  EXPECT_NEAR(boundary_condition.value(0.5 * period), 0.0, 1.0e-12 * amplitude);
  EXPECT_NEAR(boundary_condition.value(0.75 * period), -amplitude, 1.0e-12 * amplitude);
}

TEST(SinusoidalDirichletBoundaryCondition, MatchesAmplitudeTimesSineAtSampleTimes) {
  const SinusoidalDirichletBoundaryCondition boundary_condition(amplitude, frequency);

  for (const double time : {0.0, 0.1 * period, 0.37 * period, 5.6 * period}) {
    const double expected_value = amplitude * std::sin(2.0 * std::numbers::pi * frequency * time);
    EXPECT_NEAR(boundary_condition.value(time), expected_value, 1.0e-12 * amplitude) << "at t = " << time;
  }
}

TEST(SinusoidalDirichletBoundaryCondition, IsPeriodic) {
  const SinusoidalDirichletBoundaryCondition boundary_condition(amplitude, frequency);
  constexpr double time = 0.21 * period;

  EXPECT_NEAR(boundary_condition.value(time + 3.0 * period), boundary_condition.value(time), 1.0e-9 * amplitude);
}

TEST(SinusoidalDirichletBoundaryCondition, SetsOnlyMarkedBoundaryToValueAtTime) {
  constexpr int num_elems = 10;
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian1D(num_elems);
  constexpr int hgrad_order = 1;
  Discretization discretization(&mesh, hgrad_order);

  const int right_boundary_attribute = getSideNameToBoundaryAttributeForInlineMeshes(mesh.Dimension()).at("right");
  mfem::Array<int> right_boundary_marker(mesh.bdr_attributes.Max());
  right_boundary_marker = false;
  right_boundary_marker[right_boundary_attribute - 1] = true;
  mfem::Array<int> right_dof_indices;
  discretization.getFeSpace().GetEssentialTrueDofs(right_boundary_marker, right_dof_indices);
  ASSERT_EQ(right_dof_indices.Size(), 1);

  const SinusoidalDirichletBoundaryCondition boundary_condition(amplitude, frequency);
  for (const double time : {0.0, 0.1 * period, 0.6 * period}) {
    mfem::GridFunction potential(&discretization.getFeSpace());
    constexpr double initial_value = 5.6;
    potential = initial_value;

    boundary_condition.apply(potential, right_boundary_marker, time);

    for (int dof_index = 0; dof_index < potential.Size(); ++dof_index) {
      const double expected_value = dof_index == right_dof_indices[0] ? boundary_condition.value(time) : initial_value;
      EXPECT_DOUBLE_EQ(potential[dof_index], expected_value) << "at t = " << time;
    }
  }
}

} // namespace
