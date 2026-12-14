#pragma once

#include <istream>
#include <string>
#include <vector>

namespace mfpic {

/// The two columns of a table of whitespace-separated number pairs, in the order the rows were read.
struct TwoColumnData {
  std::vector<double> first_column;
  std::vector<double> second_column;
};

/**
 * @brief Read a table of two whitespace-separated numbers per line.
 *
 * Blank lines and lines whose first non-whitespace character is ``#`` are skipped, so a header can be written as
 * ``#`` comments. The values are returned as read, without any unit conversion or validation.
 *
 * @throws If a line that is not skipped does not hold exactly two numbers.
 *
 * @param[in,out] input       Stream to read the table from.
 * @param[in]     source_name Name of the source of @a input, such as a file name, used only in error messages.
 *
 * @returns The two columns of the table.
 */
TwoColumnData readTwoColumnData(std::istream& input, const std::string& source_name);

/**
 * @brief Read a file holding a table of two whitespace-separated numbers per line, as in @ref readTwoColumnData.
 *
 * @throws If the file cannot be opened, or as in @ref readTwoColumnData.
 *
 * @param[in] file_name Name of the file to read.
 *
 * @returns The two columns of the table.
 */
TwoColumnData readTwoColumnDataFile(const std::string& file_name);

} // namespace mfpic
