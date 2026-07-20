#include "problems/BondiFlow.hpp"

BondiFlow::BondiFlow(double gamma) : gamma_(gamma) {}

int BondiFlow::dimension() const {return 2;}

std::vector<std::string> BondiFlow::variableNames() const { return {"u", "a"}; }

std::vector<double> BondiFlow::computeDerivative(double r, const std::vector<double>& y) const {

    double dudr = (1.0/(r * r) - (2.0 * y[1]* y[1])/r) / (((y[1] * y[1])/y[0]) - y[0]);
    double dadr = - (y[1] * (gamma_ - 1.0)/2.0) * ((1.0/y[0]) * dudr + 2.0/r);

    return {dudr, dadr};
}