#include "problems/BondiFlow.hpp"

BondiFlow::BondiFlow(double GM, double gamma) : GM_(GM), gamma_(gamma) {}

int BondiFlow::dimension() const { return 2; }

std::vector<std::string> BondiFlow::variableNames() const { return {"u", "c2"}; }

std::vector<double> BondiFlow::computeDerivative(double r, const std::vector<double>& y) const {
    // y[0] = u  (radial velocity)
    // y[1] = c2 (sound speed squared)
    //
    // du/dr  = u * (2*c2/r - GM/r²) / (u² - c2)
    // dc2/dr = -(gamma-1) * c2 * (du/dr / u  +  2/r)
    //
    // TODO(human): implement the two ODEs above and return {dudr, dc2dr}
    return {0.0, 0.0};
}
