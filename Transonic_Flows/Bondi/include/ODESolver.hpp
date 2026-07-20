#pragma once

#include <utility>
#include <vector>

#include "ODEproblem.hpp"
#include "StepMethod.hpp"

class ODESolver {
public:
    ODESolver(const ODEProblem& problem, const StepMethod& method, const std::vector<double>& y0, double x0, double h)
        : problem_(problem), method_(method), y_(y0), x_(x0), h_(h) {}

    void advanceStep();
    std::vector<std::pair<double, std::vector<double>>> solve(double x_end);

    const std::vector<double>& getState() const;
    double getTime() const;

private:
    const ODEProblem& problem_;
    const StepMethod& method_;
    std::vector<double> y_;
    double x_;
    double h_;
};