#pragma once

#include "ODEproblem.hpp"

/* -------------------------------------------------------------------------------------------
 * Desingularized ("arc-length") Bondi flow.
 * The singular form integrates du/dr = N/D, which blows up at the sonic line (D -> 0).
 
 * Reparametrize by a dummy flow parameter s so the singularity disappears:
 *     dr/ds = D = a^2/u - u
 *     du/ds = N = 1/r^2 - 2 a^2 / r
 
 * State: y = {r, u}, independent variable s (a dummy, not physical time or radius).
 * The sound speed is closed algebraically from Bernoulli (see soundSpeedSq), so the
 * conserved energy eps is exact by construction and the critical point becomes a regular
 * saddle instead of a coordinate singularity.
 
 ? Members: eps_ = Bernoulli constant / energy at infinity (eps = u^2/2 + n*a^2 - 1/r);
 ?          n_   = polytropic index 1/(gamma - 1).
----------------------------------------------------------------------------------------------- */

class BondiFlowArcLength : public ODEProblem {
private:
    double gamma_;
    double eps_;
    double n_;

public:
    BondiFlowArcLength(double gamma, double eps);

    double soundSpeedSq(double r, double u) const;

    std::vector<double> computeDerivative(double s, const std::vector<double>& y) const override;
    int dimension() const override;
    std::vector<std::string> variableNames() const override;
};
