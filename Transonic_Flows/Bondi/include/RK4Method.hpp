#pragma once

#include "StepMethod.hpp"

class RK4Method : public StepMethod {
public:
    std::vector<double> step(const ODEProblem& problem,
                             double t,
                             const std::vector<double>& y,
                             double h) const override;
};