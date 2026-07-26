#include "problems/BondiFlowArcLength.hpp"

#include <algorithm>

BondiFlowArcLength::BondiFlowArcLength(double gamma, double eps)
    : gamma_(gamma), eps_(eps), n_(1.0 / (gamma - 1.0)) {}

int BondiFlowArcLength::dimension() const { return 2; }

std::vector<std::string> BondiFlowArcLength::variableNames() const { return {"r", "u"}; }

/* -------------------------------------------------------------------------------------------
 * a^2 closed from Bernoulli (eps = u^2/2 + n a^2 - 1/r).

 ! clamp >= 0 so the vector field stays finite where the flow is unphysical (a^2 < 0).
---------------------------------------------------------------------------------------------- */

double BondiFlowArcLength::soundSpeedSq(double r, double u) const {
    double a2 = (eps_ + (1.0/r) - 0.5 * u * u) / n_;
    return std::max(a2, 0.0);
}

/* -------------------------------------------------------------------------------------------
 * Desingularized RHS: never divide by D, so the sonic line (D -> 0) is not singular.
 * N and D are the numerator/denominator of the original du/dr = N/D; dr/ds = D, du/ds = N.
 
 ? s is a dummy parameter; the RHS has no explicit s-dependence.
---------------------------------------------------------------------------------------------- */

std::vector<double> BondiFlowArcLength::computeDerivative(double s, const std::vector<double>& y) const {
    (void)s;
    double r = y[0];
    double u = y[1];
    double a2 = soundSpeedSq(r, u);

    double N = (1.0 / (r * r)) - ((2.0 * a2) / r);
    double D = (a2 / u) - u;

    return {D, N};
}
