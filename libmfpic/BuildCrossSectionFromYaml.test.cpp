#include <libmfpic/BuildCrossSectionFromYaml.hpp>
#include <libmfpic/TabulatedCrossSection.hpp>

#include <gtest/gtest.h>
#include <yaml-cpp/yaml.h>

#include <cmath>
#include <fstream>

namespace {

using namespace mfpic;

std::string writeFile(const std::string& name, const std::string& contents) {
  const std::string file_name = testing::TempDir() + name;
  std::ofstream(file_name) << contents;
  return file_name;
}

TEST(BuildCrossSectionFromYaml, TabulatedReadsTwoColumnFile) {
  const std::string file_name = writeFile("tabulated_cross_section.dat", "# header\n1.0 2.0e-20\n3.0 6.0e-20\n");

  const std::shared_ptr<const CrossSection> cross_section =
    buildCrossSectionFromYaml(YAML::Load("{Type: Tabulated, File: " + file_name + "}"));

  ASSERT_NE(dynamic_cast<const TabulatedCrossSection*>(cross_section.get()), nullptr);
  constexpr double reduced_mass = 2.0;
  constexpr double energy = 2.0;
  EXPECT_DOUBLE_EQ(cross_section->evaluate(std::sqrt(2.0 * energy / reduced_mass), reduced_mass), 4.0e-20);
}

TEST(BuildCrossSectionFromYaml, InvalidBlocksErrorOut) {
  const std::string good_file = writeFile("good_tabulated_cross_section.dat", "0.0 1.0e-20\n");
  const std::string decreasing_file = writeFile("decreasing_tabulated_cross_section.dat", "1.0 1.0e-20\n0.0 1.0e-20\n");

  EXPECT_THROW(buildCrossSectionFromYaml(YAML::Load("Tabulated")), std::logic_error);
  EXPECT_THROW(buildCrossSectionFromYaml(YAML::Load("{File: " + good_file + "}")), std::logic_error);
  EXPECT_THROW(buildCrossSectionFromYaml(YAML::Load("{Type: Magic, File: " + good_file + "}")), std::logic_error);
  EXPECT_THROW(buildCrossSectionFromYaml(YAML::Load("{Type: Tabulated}")), std::logic_error);
  EXPECT_THROW(buildCrossSectionFromYaml(YAML::Load("{Type: Tabulated, File: no/such/file.dat}")), std::logic_error);
  EXPECT_THROW(buildCrossSectionFromYaml(YAML::Load("{Type: Tabulated, File: " + decreasing_file + "}")), std::logic_error);
}

} // namespace
