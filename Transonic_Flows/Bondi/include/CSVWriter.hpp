#pragma once

#include <string>
#include <vector>
#include <utility>

/* -------------------------------------------------------------------------------------------
 ? write(): indepColumn names the first (independent-variable) column, default "t";
 ?   arc-length runs pass "s" to avoid confusing s with r.
 ! precision: 0 (default) keeps 6 sig figs so existing output stays byte-identical;
 ?   arc-length passes 17 for a full double round-trip, so energy from the CSV is exact.
-------------------------------------------------------------------------------------------*/

class CSVWriter {
public:
    CSVWriter(const std::string& filename) : filename_(filename) {}

    void write(const std::vector<std::string>& headers,
               const std::vector<std::pair<double, std::vector<double>>>& trajectory,
               const std::string& indepColumn = "t",
               int precision = 0);

private:
    std::string filename_;
};
