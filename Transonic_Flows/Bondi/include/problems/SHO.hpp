#pragma once

#include "ODEproblem.hpp"

/* -------------------------------------------------------------------------------------------
 * Simple Harmonic Oscillator: d²x/dt² = -ω²x. State vector: y = {x, v}.
-------------------------------------------------------------------------------------------*/

class SHO : public ODEProblem {
private:
    double omega_;

public:
    SHO(double omega);

    std::vector<double> computeDerivative(double t, const std::vector<double>& y) const override;
    int dimension() const override;
    std::vector<std::string> variableNames() const override;
};
