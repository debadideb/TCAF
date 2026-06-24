#include "ODEproblem.hpp"
#include "ODESolver.hpp"
#include "RK4Method.hpp"
#include "CSVWriter.hpp"

#include <vector>
#include <iostream>
#include <string>
#include <cstdlib>
#include <cstring>

class SimpleHarmonicOscillator : public ODEProblem {
private:
    double omega_;

public:
    SimpleHarmonicOscillator(double omega) : omega_(omega) {}

    std::vector<double> computeDerivative(double t, const std::vector<double>& y) const override {
        return {y[1], -omega_ * omega_ * y[0]};
    }
    int dimension() const override {
        return 2;
    }
    std::vector<std::string> variableNames() const override {
        return {"x", "v"};
    }
};

int main(int argc, char* argv[]) {

    double omega  = 1.0;
    double t_end  = 20.0;
    double h      = 0.01;
    std::string output = "../output/SHO_solution.csv";

    for (int i = 1; i + 1 < argc; ++i) {
        if (std::strcmp(argv[i], "--omega") == 0) {
            omega = std::strtod(argv[++i], nullptr);
        } else if (std::strcmp(argv[i], "--t_end") == 0) {
            t_end = std::strtod(argv[++i], nullptr);
        } else if (std::strcmp(argv[i], "--h") == 0) {
            h = std::strtod(argv[++i], nullptr);
        } else if (std::strcmp(argv[i], "--output") == 0) {
            output = argv[++i];
        }
    }

    SimpleHarmonicOscillator problemSHO(omega);
    RK4Method rk4;

    std::vector<double> y0 = {1.0, 0.0};

    ODESolver solver(problemSHO, rk4, y0, 0.0, h);
    auto trajectory = solver.solve(t_end);

    CSVWriter writer(output);
    writer.write(problemSHO.variableNames(), trajectory);

    return 0;
}
