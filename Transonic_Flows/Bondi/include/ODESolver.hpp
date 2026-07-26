#pragma once

#include <cstddef>
#include <functional>
#include <utility>
#include <vector>

#include "ODEproblem.hpp"
#include "StepMethod.hpp"

/* -------------------------------------------------------------------------------------------
 ? StopCondition: a value-based stop test -- returns true when the run should terminate,
 ?   given the current independent variable x and state y (used by solveUntil).
 ? solve(x_end): terminate on the independent variable reaching x_end (original behavior).
 ? solveUntil(stop, maxSteps): terminate when stop(x, y) is true or after maxSteps steps
 ?   (a safety cap). Needed for arc-length runs, where the required s-span is unknown a priori.
-------------------------------------------------------------------------------------------*/

class ODESolver {
public:
    ODESolver(const ODEProblem& problem, const StepMethod& method, const std::vector<double>& y0, double x0, double h)
        : problem_(problem), method_(method), y_(y0), x_(x0), h_(h) {}

    using StopCondition = std::function<bool(double x, const std::vector<double>& y)>;

    void advanceStep();

    std::vector<std::pair<double, std::vector<double>>> solve(double x_end);

    std::vector<std::pair<double, std::vector<double>>> solveUntil(const StopCondition& stop, std::size_t maxSteps);

    const std::vector<double>& getState() const;
    double getTime() const;

private:
    const ODEProblem& problem_;
    const StepMethod& method_;
    std::vector<double> y_;
    double x_;
    double h_;
};
