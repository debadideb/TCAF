#pragma once

#include <utility>
#include <vector>

#include "ODEproblem.hpp"
#include "StepMethod.hpp"

class ODESolver {
public:
    ODESolver(const ODEProblem& problem, const StepMethod& method, const std::vector<double>& y0, double t0, double h)
        : problem_(problem), method_(method), y_(y0), t_(t0), h_(h) {}

    void advanceStep();
    std::vector<std::pair<double, std::vector<double>>> solve(double t_end);

    const std::vector<double>& getState() const;
    double getTime() const;

private:
    const ODEProblem& problem_;
    const StepMethod& method_;
    std::vector<double> y_;
    double t_;
    double h_;
};