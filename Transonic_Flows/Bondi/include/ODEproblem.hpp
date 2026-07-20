#pragma once

#include <string>
#include <vector>

class ODEProblem {
public:
    virtual ~ODEProblem() = default;

    virtual std::vector<double> computeDerivative(double x, const std::vector<double>& y) const = 0;
    virtual int dimension() const = 0;
    virtual std::vector<std::string> variableNames() const = 0;
};

// inline ODEProblem::~ODEProblem() = default;
