#include "tcaf/core/ExactRiemannSolver.hpp"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <limits>

#include "tcaf/core/VarConversion.hpp"
#include "tcaf/core/Variables.hpp"

namespace {
    struct PressureFunc {
        double pressureFunction;
        double pressureFunctionDerivative;
    };
    PressureFunc pressureFunctionHelper(double p, double rhoK, double pK, double aK, double gamma) {

        assert(p > 0 && "Pressure solution in the star region must be positive");
        assert(rhoK > 0 && "Initial density must be positive");
        assert(pK > 0 && "Initial Pressure must be positive");

        PressureFunc Pfunc;

        if (p > pK) {
            /*====================================================================================*
             *                            -  For Shock on K-Side  -                               *
             *====================================================================================*/
            double A_K = 2 / ((gamma + 1) * rhoK);
            double B_K = ((gamma - 1) / (gamma + 1)) * pK;
            double invQk = std::sqrt(A_K / (p + B_K));

            Pfunc.pressureFunction = (p - pK) * invQk;
            Pfunc.pressureFunctionDerivative = invQk * (1 - (p - pK) / (2 * (p + B_K)));

        } else {
            /*====================================================================================*
             *                                                                                    *
             *                           -  For Rarefaction on K-Side  -                          *
             *                                                                                    *
             *====================================================================================*/
            double z = (gamma - 1) / (2 * gamma);
            double pRatioPowZ = std::pow((p / pK), z);

            Pfunc.pressureFunction = (2 * aK / (gamma - 1)) * (pRatioPowZ - 1);
            Pfunc.pressureFunctionDerivative = (1 / (rhoK * aK)) * (pK / p) * pRatioPowZ;
        }

        return Pfunc;
    }
}
tcaf::ExactRiemannSolver::ExactRiemannSolver(const IdealGasEOS& eos) : eos_(eos) {}

tcaf::ExactRiemannSolver::StarRegionState
tcaf::ExactRiemannSolver::solveStarRegion(std::span<const double> WL, std::span<const double> WR) const {

    assert(WL.size() == NVAR && "Left state's span size doesn't match NVAR in Variables.hpp");
    assert(WR.size() == NVAR && "Right state's span size doesn't match NVAR in Variables.hpp");

    StarRegionState starState{};

    double rhoL = WL[RHO];
    double uL = WL[AX0_VEL];
    double pL = WL[PRES];
    double rhoR = WR[RHO];
    double uR = WR[AX0_VEL];
    double pR = WR[PRES];
    const double gamma = eos_.gamma();

    assert((rhoL > 0 && rhoR > 0) && "Initial density must be positive");
    assert((pL > 0 && pR > 0) && "Initial pressure must be positive");

    double aL = eos_.soundSpeed(rhoL, pL);
    double aR = eos_.soundSpeed(rhoR, pR);

    assert((uR - uL) < (2 * (aL + aR) / (gamma - 1)) && "No positive pressure exists in star region");

    /*============================================================================================================*
     *     - Initial Guess for pressure p, needed for Newton-Raphson method to solve the pressure equation        *
     *       numerically.                                                                                         *
     *                                                                                                            *
     *     - A hybrid approach of "Two-Rarefaction Approximation" (p_TR) and "Linearised solution based on        *
     *       Primitive variable" (p_PV) is adapted for initial guess value.                                       *
     *============================================================================================================*/

    double z = (gamma - 1) / (2 * gamma);
    double p_PV = (1.0 / 2.0) * (pL + pR) - (1.0 / 8.0) * (uR - uL) * (rhoL + rhoR) * (aL + aR);

    if (p_PV < std::min(pL, pR)) {
        double p_TR = std::pow((aL + aR - 0.5 * (gamma - 1) * (uR - uL)) /
                                   (aL / std::pow(pL, z) + aR / std::pow(pR, z)),
                               (1 / z));
        starState.p = p_TR;
    } else {
        starState.p = p_PV;
    }
    /*=================================================================================================*
     *                                --- Newton - Raphson Method ---                                  *
     *=================================================================================================*/

    int i_iter = 0;
    int max_iteration = 1000;
    double tol = 1e-12;
    double eps = std::numeric_limits<double>::epsilon();
    bool isConverged = false;

    while (i_iter <= max_iteration) {
        auto [f_L, f_L_prime] = pressureFunctionHelper(starState.p, rhoL, pL, aL, gamma);
        auto [f_R, f_R_prime] = pressureFunctionHelper(starState.p, rhoR, pR, aR, gamma);

        double fP = f_L + f_R + (uR - uL);
        double fP_prime = f_L_prime + f_R_prime;

        double pNew = starState.p - (fP / fP_prime);

        if (pNew <= 0) {
            pNew = 0.000001 * std::min(pL, pR);
        } else {
            double delp = std::abs(pNew - starState.p) / (0.5 * (pNew + starState.p));
            double noiseLevelfp = eps * (std::abs(f_L) + std::abs(f_R) + std::abs(uR - uL));

            if ((delp <= tol) || (std::abs(fP) <= noiseLevelfp)) {
                isConverged = true;
            }
        }
        starState.p = pNew;
        i_iter++;

        if (isConverged == true) {
            break;
        }
    }

    assert(isConverged && "Newton iteration for the star-region pressure did not converge");

    auto [f_L, f_L_prime] = pressureFunctionHelper(starState.p, rhoL, pL, aL, gamma);
    auto [f_R, f_R_prime] = pressureFunctionHelper(starState.p, rhoR, pR, aR, gamma);

    starState.u = 0.5 * (uL + uR) + 0.5 * (f_R - f_L);

    return starState;
}

void tcaf::ExactRiemannSolver::riemannSolutionAtS(std::span<const double> WL, std::span<const double> WR,
                                                  tcaf::ExactRiemannSolver::StarRegionState starState,
                                                  double S, std::span<double> W) const {

    assert(WL.size() == NVAR && "Left state's span size doesn't match NVAR in Variables.hpp");
    assert(WR.size() == NVAR && "Right state's span size doesn't match NVAR in Variables.hpp");
    assert(W.size() == NVAR && "Sampled state's span size doesn't match NVAR in Variables.hpp");

    /*====================================================================================================*
     *                                                                                                    *
     *   - The ray x/t = S sees only ONE side of the contact: the left side if S <= u*, else the right.   *
     *     So pick that side's state W_K once, and work with W_K only.                                    *
     *                                                                                                    *
     *   - sigma = -1 (left) or +1 (right) is the mirror x -> -x. With it, every right-side formula       *
     *     is the left-side formula (Toro 4.5), so one block below serves both sides.                     *
     *                                                                                                    *
     *====================================================================================================*/

    const bool isLeftOfContact = (S <= starState.u);
    const std::span<const double> WK = isLeftOfContact ? WL : WR;
    const double sigma = isLeftOfContact ? -1.0 : 1.0;

    const double rhoK = WK[RHO];
    const double uK = WK[AX0_VEL];
    const double pK = WK[PRES];
    const double aK = eos_.soundSpeed(rhoK, pK);

    const double gamma = eos_.gamma();
    const double G = (gamma - 1) / (gamma + 1);
    const double z = (gamma - 1) / (2 * gamma);

    double rhoStarK;

    if (starState.p > pK) {
        /*=============================================================================================*
         *                                -- When K Wave = SHOCK --                                    *
         *=============================================================================================*/
        const double A_K = 2 / ((gamma + 1) * rhoK);
        const double B_K = G * pK;
        const double S_K = uK + sigma * std::sqrt((starState.p + B_K) / A_K) / rhoK;

        if (sigma * (S - S_K) > 0) {
            std::ranges::copy(WK, W.begin());
            return;
        }
        rhoStarK = rhoK * ((starState.p / pK + G) / (G * (starState.p / pK) + 1));

    } else {
        /*=============================================================================================*
         *                              -- When K Wave = RAREFACTION --                                *
         *=============================================================================================*/
        const double S_HK = uK + sigma * aK;                                            // fan head
        const double S_TK = starState.u + sigma * aK * std::pow((starState.p / pK), z); // fan tail

        if (sigma * (S - S_HK) >= 0) {
            std::ranges::copy(WK, W.begin());
            return;
        }
        if (sigma * (S - S_TK) >= 0) {
            const double fanBase = 2 / (gamma + 1) - sigma * G * (1 / aK) * (uK - S);

            W[RHO] = rhoK * std::pow(fanBase, 2 / (gamma - 1));
            W[AX0_VEL] = (2 / (gamma + 1)) * (-sigma * aK + 0.5 * (gamma - 1) * uK + S);
            W[AX1_VEL] = WK[AX1_VEL];
            W[PRES] = pK * std::pow(fanBase, 2 * gamma / (gamma - 1));
            return;
        }
        rhoStarK = rhoK * std::pow((starState.p / pK), 1 / gamma);
    }

    /*=================================================================================================*
     *   Star region on side K: u* and p* belong to the contact; v is carried passively from side K.   *
     *=================================================================================================*/
    W[RHO] = rhoStarK;
    W[AX0_VEL] = starState.u;
    W[AX1_VEL] = WK[AX1_VEL];
    W[PRES] = starState.p;
}

void tcaf::ExactRiemannSolver::computeFlux(std::span<const double> WL, std::span<const double> WR,
                                           std::span<double> F) const {

    /*=============================================================================================*
     *         -- Computes Flux at S = x/t = 0. S = 0 is basically interface between two           *
     *         -- adjacent grids at (i, j) and (i+1, j)                                            *
     *=============================================================================================*/

    StarRegionState starState = solveStarRegion(WL, WR);
    std::array<double, NVAR> W0;
    riemannSolutionAtS(WL, WR, starState, 0.0, W0);

    assert(F.size() == NVAR && "Flux's span size doesn't match NVAR in Variables.hpp");

    std::array<double, NVAR> U0;
    toConserved(W0, eos_, U0);

    F[DENS] = U0[DENS] * W0[AX0_VEL];
    F[AX0_MOM] = U0[AX0_MOM] * W0[AX0_VEL] + W0[PRES];
    F[AX1_MOM] = U0[AX1_MOM] * W0[AX0_VEL];
    F[ENERGY] = (U0[ENERGY] + W0[PRES]) * W0[AX0_VEL];
}