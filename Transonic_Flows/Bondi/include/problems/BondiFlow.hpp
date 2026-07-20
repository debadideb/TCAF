#pragma once

#include "ODEproblem.hpp"

class BondiFlow : public ODEProblem {
private:
    double gamma_;

public:
    BondiFlow(double gamma);

    std::vector<double> computeDerivative(double r, const std::vector<double>& y) const override;
    int dimension() const override;
    std::vector<std::string> variableNames() const override;

};
