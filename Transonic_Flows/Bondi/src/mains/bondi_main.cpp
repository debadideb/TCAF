#include "problems/BondiFlow.hpp"
#include "ODESolver.hpp"
#include "RK4Method.hpp"
#include "CSVWriter.hpp"

#include <vector>
#include <string>
#include <cmath>
#include <cstdlib>
#include <cstring>

int main(int argc, char* argv[]) {
    // Physical parameters
    double GM    = 1.0;
    double gamma = 1.4;
    double c_inf = 1.0;   // sound speed at infinity
    double h     = -0.01; // negative: integrating inward (r decreasing)
    std::string output = "../output/Bondi_solution.csv";

    for (int i = 1; i + 1 < argc; ++i) {
        if      (std::strcmp(argv[i], "--GM")     == 0) GM     = std::strtod(argv[++i], nullptr);
        else if (std::strcmp(argv[i], "--gamma")  == 0) gamma  = std::strtod(argv[++i], nullptr);
        else if (std::strcmp(argv[i], "--c_inf")  == 0) c_inf  = std::strtod(argv[++i], nullptr);
        else if (std::strcmp(argv[i], "--h")      == 0) h      = std::strtod(argv[++i], nullptr);
        else if (std::strcmp(argv[i], "--output") == 0) output = argv[++i];
    }

    // TODO(human): compute sonic point radius r_c and sound speed c2_c
    // Hint: r_c = GM*(5 - 3*gamma) / (4*c_inf*c_inf)
    //       c2_c = 2*c_inf*c_inf / (5 - 3*gamma)
    // Then set initial conditions just outside r_c:
    //   r0  = r_c + small_epsilon
    //   u0  = sqrt(c2_c) - small_correction   (just below sonic speed)
    //   c2_0 = c2_c + small_correction
    // And integrate inward to r_end (e.g. 0.1 * r_c)

    return 0;
}
