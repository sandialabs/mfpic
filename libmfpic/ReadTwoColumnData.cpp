#include <libmfpic/Errors.hpp>
#include <libmfpic/ReadTwoColumnData.hpp>

#include <algorithm>
#include <cctype>
#include <fstream>
#include <sstream>

namespace mfpic {

namespace {

bool isSkippedLine(const std::string& line) {
  const auto first_non_whitespace = std::ranges::find_if_not(line, [](unsigned char character) {
    return std::isspace(character);
  });
  return first_non_whitespace == line.end() or *first_non_whitespace == '#';
}

} // namespace

TwoColumnData readTwoColumnData(std::istream& input, const std::string& source_name) {
  TwoColumnData data;
  std::string line;
  for (int line_number = 1; std::getline(input, line); ++line_number) {
    if (isSkippedLine(line)) continue;

    std::istringstream line_stream(line);
    double first_value = 0.0;
    double second_value = 0.0;
    const bool read_two_numbers = static_cast<bool>(line_stream >> first_value >> second_value);
    const bool line_has_nothing_else = (line_stream >> std::ws).eof();
    if (not read_two_numbers or not line_has_nothing_else) {
      errorWithUserMessage("In \"" + source_name + "\", at line " + std::to_string(line_number) +
        ": expected exactly two numbers, but found \"" + line + "\".");
    }
    data.first_column.push_back(first_value);
    data.second_column.push_back(second_value);
  }
  return data;
}

TwoColumnData readTwoColumnDataFile(const std::string& file_name) {
  std::ifstream file(file_name);
  if (not file) {
    errorWithUserMessage("Could not open \"" + file_name + "\" to read two-column data.");
  }
  return readTwoColumnData(file, file_name);
}

} // namespace mfpic
