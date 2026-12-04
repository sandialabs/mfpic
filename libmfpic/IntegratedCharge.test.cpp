#include <libmfpic/IntegratedCharge.hpp>

#include <gtest/gtest.h>

#include <memory>

namespace {

using namespace mfpic;

TEST(IntegratedCharge, ScaleMultipliesEveryDOF) {
  std::shared_ptr<mfem::Mesh> mesh = std::make_shared<mfem::Mesh>(mfem::Mesh::MakeCartesian1D(4, 1.0));
  Discretization discretization(mesh.get(), 1, FETypes::HGRAD);
  IntegratedCharge integrated_charge(discretization);
  for (int dof = 0; dof < integrated_charge.getIntegratedCharge().Size(); ++dof) {
    integrated_charge.setIntegratedChargeValue(dof, dof + 1.0);
  }

  integrated_charge.scale(-2.5);

  for (int dof = 0; dof < integrated_charge.getIntegratedCharge().Size(); ++dof) {
    EXPECT_DOUBLE_EQ(integrated_charge.getIntegratedChargeValue(dof), -2.5 * (dof + 1.0));
  }
}

} // namespace
