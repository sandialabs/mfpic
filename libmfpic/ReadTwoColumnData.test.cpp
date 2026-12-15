#include <libmfpic/ReadTwoColumnData.hpp>

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <fstream>
#include <sstream>

namespace {

using namespace mfpic;
using namespace ::testing;

TwoColumnData readFromString(const std::string& contents) {
  std::istringstream input(contents);
  return readTwoColumnData(input, "test input");
}

std::string errorMessageFromReading(const std::string& contents) {
  try {
    readFromString(contents);
  }
  catch (const std::logic_error& error) {
    return error.what();
  }
  return "";
}

TEST(ReadTwoColumnData, ReadsColumnsInOrder) {
  const TwoColumnData data = readFromString("0.0 1.0e-20\n1.602e-19 2.5e-20\n3.2e-18 7\n");

  EXPECT_THAT(data.first_column, ElementsAre(0.0, 1.602e-19, 3.2e-18));
  EXPECT_THAT(data.second_column, ElementsAre(1.0e-20, 2.5e-20, 7.0));
}

TEST(ReadTwoColumnData, SkipsCommentsAndBlankLinesAndToleratesExtraWhitespace) {
  const TwoColumnData data = readFromString(
    "# Col. 1: center-of-mass energy (J)\n"
    "# Col. 2: cross section (m^2)\n"
    "\n"
    "   \t\n"
    "  # indented comment\n"
    "\t1.0\t2.0  \r\n"
    "  3.0   4.0\n");

  EXPECT_THAT(data.first_column, ElementsAre(1.0, 3.0));
  EXPECT_THAT(data.second_column, ElementsAre(2.0, 4.0));
}

TEST(ReadTwoColumnData, ReadsLastLineWithoutNewline) {
  const TwoColumnData data = readFromString("1.0 2.0\n3.0 4.0");

  EXPECT_THAT(data.first_column, ElementsAre(1.0, 3.0));
  EXPECT_THAT(data.second_column, ElementsAre(2.0, 4.0));
}

TEST(ReadTwoColumnData, EmptyInputGivesEmptyColumns) {
  const TwoColumnData data = readFromString("# only a header\n\n");

  EXPECT_TRUE(data.first_column.empty());
  EXPECT_TRUE(data.second_column.empty());
}

TEST(ReadTwoColumnData, LinesWithoutExactlyTwoNumbersErrorOut) {
  EXPECT_THROW(readFromString("1.0\n"), std::logic_error);
  EXPECT_THROW(readFromString("1.0 2.0 3.0\n"), std::logic_error);
  EXPECT_THROW(readFromString("1.0 oops\n"), std::logic_error);
  EXPECT_THROW(readFromString("energy cross_section\n1.0 2.0\n"), std::logic_error);
  EXPECT_THROW(readFromString("1.0 2.0 # trailing comment\n"), std::logic_error);
}

TEST(ReadTwoColumnData, ErrorNamesSourceAndLine) {
  const std::string message = errorMessageFromReading("# header\n1.0 2.0\n3.0\n");

  EXPECT_THAT(message, HasSubstr("\"test input\""));
  EXPECT_THAT(message, HasSubstr("line 3"));
}

TEST(ReadTwoColumnDataFile, ReadsFile) {
  const std::string file_name = testing::TempDir() + "two_column_data.dat";
  std::ofstream(file_name) << "# header\n1.0 2.0\n3.0 4.0\n";

  const TwoColumnData data = readTwoColumnDataFile(file_name);

  EXPECT_THAT(data.first_column, ElementsAre(1.0, 3.0));
  EXPECT_THAT(data.second_column, ElementsAre(2.0, 4.0));
}

TEST(ReadTwoColumnDataFile, ErrorInFileNamesFile) {
  const std::string file_name = testing::TempDir() + "malformed_two_column_data.dat";
  std::ofstream(file_name) << "1.0 2.0\n3.0\n";

  EXPECT_THAT([&] { readTwoColumnDataFile(file_name); },
    ThrowsMessage<std::logic_error>(AllOf(HasSubstr(file_name), HasSubstr("line 2"))));
}

TEST(ReadTwoColumnDataFile, MissingFileErrorsOutNamingFile) {
  const std::string file_name = "no/such/two_column_data.dat";

  EXPECT_THAT([&] { readTwoColumnDataFile(file_name); }, ThrowsMessage<std::logic_error>(HasSubstr(file_name)));
}

} // namespace
