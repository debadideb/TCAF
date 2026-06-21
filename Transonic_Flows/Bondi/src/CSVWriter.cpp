#include <fstream>
#include <stdexcept>

#include "CSVWriter.hpp"

void CSVWriter::write(const std::vector<std::string>& headers,
                      const std::vector<std::pair<double, std::vector<double>>>& trajectory) {

    std::ofstream file(filename_);

    if (!file.is_open())
        throw std::runtime_error("Could not open file: " + filename_);

    file << "t";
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