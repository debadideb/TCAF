#include "tcaf/core/IdealGasEOS.hpp"
#include <cassert>
#include <cmath>

tcaf::IdealGasEOS::IdealGasEOS(double gamma) : gamma_(gamma) {
    assert(gamma_ > 1.0);
}

double tcaf::IdealGasEOS::pressure(double rho, double e) const {

    double p = (gamma_ - 1.0) * rho * e;
    return p;
}

double tcaf::IdealGasEOS::internalEnergy(double rho, double p) const {

    double e = p / ((gamma_ - 1.0) * rho);
    return e;
}

double tcaf::IdealGasEOS::soundSpeed(double rho, double p) const {

    double C_sound = std::sqrt((gamma_ * p) / rho);
    return C_sound;
}