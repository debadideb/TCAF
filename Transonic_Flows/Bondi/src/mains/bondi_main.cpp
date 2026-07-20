#include "problems/BondiFlow.hpp"
#include "ODESolver.hpp"
#include "RK4Method.hpp"
#include "CSVWriter.hpp"

#include <vector>
#include <string>
#include <cstdlib>
#include <cstring>
#include <cmath>

int main(int argc, char* argv[]) {
    double gamma = 4.0/3.0;
    double r_init = 100.0;
    double r_end = 1.0;
    double E_init = 0.01;
    double u_0 = 0.000001;
    double h = - 0.01;
    std::string output = "../output/Bondi_Anlytical_Solution/Bondi_solution.csv";

    for (int i = 1; i + 1 < argc; ++i) {
        if      (std::strcmp(argv[i], "--gamma")  == 0) gamma  = std::strtod(argv[++i], nullptr);
        else if (std::strcmp(argv[i], "--r_init") == 0) r_init = std::strtod(argv[++i], nullptr);
        else if (std::strcmp(argv[i], "--r_end") == 0)  r_end  = std::strtod(argv[++i], nullptr);
        else if (std::strcmp(argv[i], "--E_init") == 0) E_init = std::strtod(argv[++i], nullptr);
        else if (std::strcmp(argv[i], "--u_0")    == 0) u_0    = std::strtod(argv[++i], nullptr);
        else if (std::strcmp(argv[i], "--h")      == 0) h      = std::strtod(argv[++i], nullptr);
        else if (std::strcmp(argv[i], "--output") == 0) output = argv[++i];
    }

    BondiFlow problem(gamma);
    RK4Method rk4;

    double Init_Cs = std::sqrt(E_init*(gamma - 1.0));
    std::vector<double> y0 = {u_0, Init_Cs};

    ODESolver solver(problem, rk4, y0, r_init, h);
    auto trajectory = solver.solve(r_end);

    CSVWriter writer(output);
    writer.write(problem.variableNames(), trajectory);

    return 0;

}
