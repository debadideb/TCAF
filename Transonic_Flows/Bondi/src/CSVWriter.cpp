#include <fstream>
#include <stdexcept>

#include "CSVWriter.hpp"

/* -------------------------------------------------------------------------------------------
 ! precision 0 leaves the stream default (6 sig figs) so legacy output is unchanged.
-------------------------------------------------------------------------------------------*/

void CSVWriter::write(const std::vector<std::string>& headers,
                      const std::vector<std::pair<double, std::vector<double>>>& trajectory,
                      const std::string& indepColumn,
                      int precision) {

    std::ofstream file(filename_);

    if (!file.is_open())
        throw std::runtime_error("Could not open file: " + filename_);

    if (precision > 0)
        file.precision(precision);

    file << indepColumn;
    for (const auto& name : headers)
        file << "," << name;
    file << "\n";

    for (const auto& [t, y] : trajectory) {
        file << t;
        for (const auto& val : y)
            file << "," << val;
        file << "\n";
    }
}
