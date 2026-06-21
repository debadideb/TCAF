#include "ODESolver.hpp"

using Trajectory = std::vector<std::pair<double, std::vector<double>>>;

const std::vector<double>& ODESolver::getState() const {
    return y_;
}

double ODESolver::getTime() const {
    return t_;
}

void ODESolver::advanceStep() {
    y_ = method_.step(problem_, t_, y_, h_);
    t_ += h_;
}

Trajectory ODESolver::solve(double t_end) {
    Trajectory systemHistory;
    systemHistory.push_back({t_, y_});

    while (t_ < t_end) {
        if (t_ + h_ > t_end)
            h_ = t_end - t_;

        advanceStep();
        systemHistory.push_back({t_, y_});
    }
    return systemHistory;
}