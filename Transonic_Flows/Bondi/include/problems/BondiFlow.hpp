#pragma once

#include "ODEproblem.hpp"

// Bondi spherical accretion flow
// Independent variable : r (radius)
// State vector         : y = {u, c2}  where u = radial velocity, c2 = sound speed squared
// Parameters           : GM (gravitational parameter), gamma (adiabatic index)
class BondiFlow : public ODEProblem {
private:
    double GM_;
    double gamma_;

public:
    BondiFlow(double GM, double gamma);

    std::vector<double> computeDerivative(double r, const std::vector<double>& y) const override;
    int dimension() const override;
    std::vector<std::string> variableNames() const override;
};
