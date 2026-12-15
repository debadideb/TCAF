#include "tcaf/core/VarConversion.hpp"

#include <cassert>
#include <cstddef>
#include <span>

#include "tcaf/core/EOS.hpp"
#include "tcaf/core/Variables.hpp"

void tcaf::toPrimitive(std::span<const double> U, const EOS& eos, std::span<double> W) {

    assert(U.size() == NVAR &&
           "Conserved Variable's span size doesn't match with the declared one in Variables.hpp");

    assert(W.size() == NVAR &&
           "Primitive Variable's span size doesn't match with the declared one in Variables.hpp");

    double rho = U[DENS];

    assert(rho > 0 && "rho = 0.0, is not acceptable as denominator can not be zero while converting Conseved "
                      "variable to Primitive");

    double u = U[AX0_MOM] / rho;
    double v = U[AX1_MOM] / rho;
    double e = (U[ENERGY] / rho) - 0.5 * (u * u + v * v);

    W[RHO] = rho;
    W[AX0_VEL] = u;
    W[AX1_VEL] = v;
    W[PRES] = eos.pressure(rho, e);
}

void tcaf::toConserved(std::span<const double> W, const EOS& eos, std::span<double> U) {

    assert(W.size() == NVAR &&
           "Primitive Variable's span size doesn't match with the declared one in Variables.hpp");

    assert(U.size() == NVAR &&
           "Conserved Variable's span size doesn't match with the declared one in Variables.hpp");

    double rho = W[RHO];
    double u = W[AX0_VEL];
    double v = W[AX1_VEL];
    double p = W[PRES];

    assert(rho > 0.0 &&
           "rho = 0.0, is not acceptable as denominator can not be zero while converting Primitive "
           "variable to Conserved");

    double e = eos.internalEnergy(rho, p);

    U[DENS] = rho;
    U[AX0_MOM] = rho * u;
    U[AX1_MOM] = rho * v;
    U[ENERGY] = rho * (0.5 * (u * u + v * v) + e);
}
