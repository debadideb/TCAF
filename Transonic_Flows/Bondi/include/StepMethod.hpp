#pragma once

#include <vector>
#include "ODEproblem.hpp"

class StepMethod {
public:
    virtual ~StepMethod() = default;

    virtual std::vector<double> step(const ODEProblem& problem,
                                     double t,
                                     const std::vector<double>& y,
                                     double h) const = 0;
};