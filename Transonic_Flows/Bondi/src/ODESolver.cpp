#include "ODESolver.hpp"
#include <cmath>

using Trajectory = std::vector<std::pair<double, std::vector<double>>>;

const std::vector<double>& ODESolver::getState() const {
    return y_;
}

double ODESolver::getTime() const {
    return x_;
}

void ODESolver::advanceStep() {
    y_ = method_.step(problem_, x_, y_, h_);
    x_ += h_;
}

Trajectory ODESolver::solve(double x_end) {
    Trajectory systemHistory;
    systemHistory.push_back({x_, y_});

    while (h_ * (x_end - x_) > 0) {
        if (std::abs(h_) > std::abs(x_end - x_))
            h_ = x_end - x_;

        advanceStep();
        systemHistory.push_back({x_, y_});
    }
    return systemHistory;
}

Trajectory ODESolver::solveUntil(const StopCondition& stop, std::size_t  maxSteps) {
    Trajectory systemHistory;
    systemHistory.push_back({x_, y_});

    for (std::size_t i = 0; i < maxSteps; i++){
        advanceStep();
        systemHistory.push_back({x_, y_});
        
        if (stop(x_, y_)) 
            break;
    }

    return systemHistory;
}