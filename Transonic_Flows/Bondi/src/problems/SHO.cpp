#include "problems/SHO.hpp"

SHO::SHO(double omega) : omega_(omega) {}

int SHO::dimension() const { return 2; }

std::vector<std::string> SHO::variableNames() const { return {"x", "v"}; }

std::vector<double> SHO::computeDerivative(double t, const std::vector<double>& y) const {
    return {y[1], -omega_ * omega_ * y[0]};
}
