#pragma once

#include <string>
#include <vector>
#include <utility>

class CSVWriter {
public:
    CSVWriter(const std::string& filename) : filename_(filename) {}

    void write(const std::vector<std::string>& headers,
               const std::vector<std::pair<double, std::vector<double>>>& trajectory);

private:
    std::string filename_;
};