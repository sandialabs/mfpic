#include <libmfpic/BuildCrossSectionFromYaml.hpp>
#include <libmfpic/Errors.hpp>
#include <libmfpic/ReadTwoColumnData.hpp>
#include <libmfpic/TabulatedCrossSection.hpp>

#include <yaml-cpp/yaml.h>

#include <array>
#include <functional>
#include <string>
#include <string_view>

namespace mfpic {

namespace {

std::shared_ptr<const CrossSection> buildTabulatedCrossSectionFromYaml(const YAML::Node& cross_section_node) {
  const YAML::Node file_name_node = cross_section_node["File"];
  if (not file_name_node) {
    errorWithUserMessage(formatParseMessage(cross_section_node, "File is required for a Tabulated cross section!"));
  }
  TwoColumnData table = readTwoColumnDataFile(file_name_node.as<std::string>());
  return std::make_shared<TabulatedCrossSection>(std::move(table.first_column), std::move(table.second_column));
}

struct CrossSectionTypeToBuilder {
  std::string_view name;
  std::function<std::shared_ptr<const CrossSection>(const YAML::Node& cross_section_node)> build;
};

const std::array cross_section_types{
  CrossSectionTypeToBuilder{"Tabulated", buildTabulatedCrossSectionFromYaml},
};

std::string listCrossSectionTypes() {
  std::string names;
  for (const CrossSectionTypeToBuilder& type : cross_section_types) {
    names += (names.empty() ? "" : ", ") + std::string(type.name);
  }
  return names;
}

} // namespace

std::shared_ptr<const CrossSection> buildCrossSectionFromYaml(const YAML::Node& cross_section_node) {
  if (not cross_section_node.IsMap()) {
    errorWithUserMessage(formatParseMessage(cross_section_node, "Cross Section must be a map with a Type!"));
  }
  if (not cross_section_node["Type"]) {
    errorWithUserMessage(formatParseMessage(cross_section_node, "Type is required for a Cross Section!"));
  }
  const std::string type_name = cross_section_node["Type"].as<std::string>();
  for (const CrossSectionTypeToBuilder& type : cross_section_types) {
    if (type.name == type_name) return type.build(cross_section_node);
  }
  errorWithUserMessage(formatParseMessage(cross_section_node["Type"],
    "Unrecognized Cross Section Type \"" + type_name + "\"! Options are: " + listCrossSectionTypes() + "."));
}

} // namespace mfpic
