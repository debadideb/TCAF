#include "RK4Method.hpp"

std::vector<double> RK4Method::step(const ODEProblem& problem,
                                     double t,
                                     const std::vector<double>& y,
                                     double h) const {

    int n = static_cast<int>(y.size());
    std::vector<double> y_temp(n);
    std::vector<double> y_new(n);

    auto k1 = problem.computeDerivative(t, y);

    for (int i = 0; i < n; i++) {
        y_temp[i] = y[i] + (h/2.0) * k1[i];
    }
    auto k2 = problem.computeDerivative(t + h/2.0, y_temp);

    for (int i = 0; i < n; i++) {
        y_temp[i] = y[i] + (h/2.0) * k2[i];
    }
    auto k3 = problem.computeDerivative(t + h/2.0, y_temp);

    for (int i = 0; i < n; i++) {
        y_temp[i] = y[i] + h * k3[i];
    }
    auto k4 = problem.computeDerivative(t + h, y_temp);

    for (int i = 0; i < n; i++) {
        y_new[i] = y[i] + (h/6.0) * (k1[i] + 2.0*k2[i] + 2.0*k3[i] + k4[i]);
    }

    return y_new;
}