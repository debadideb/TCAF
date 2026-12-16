// ExactRiemannSolver: standalone numerical test (Subphase 0.1, item 6 -> Checkpoint 2).
//
// Reference values: analysis/riemann_reference.py (Python Decimal, 80 digits), with its own
// Newton iteration, its own sampler (written out separately for each side, no sigma trick) and
// its own flux -- nothing shared with the C++. Each reference was computed from the exact double
// this test passes in, not from the decimals printed in Toro's tables.
//
//   Why that matters: Toro prints Test 5's u* = 8.68975. He computed Test 5 from the UNROUNDED
//   outputs of Tests 3 and 4 (Test 5 is their two shocked states colliding). With Table 4.1's
//   inputs as printed, the exact answer is 8.68977 -- a 2.8e-6 difference that a test at
//   >= 6 significant figures would report as a solver bug.
//
// Measured when these values were frozen (2026-12-15, clang 22 + gcc 16): every star value and
// every flux within 8e-16 of the reference. TOL_REF sits ~1000x above that and ~1e7x below
// Toro's printed digits. Note: loosening the Newton tolerance from 1e-12 to 1e-6 changes
// nothing measurable here (quadratic convergence: the accepted iterate is ~tol^2 accurate), so
// these checks guard the FORMULAS, not the stopping test.
//
// Coverage note: none of Toro's five tests samples S = 0 inside a rarefaction fan (Test 5's
// S = 0 is in the unshocked left state, so its flux does not depend on p* at all). The two
// sonic-fan cases are the only flux checks that reach the fan branch.
//
// Rejected inputs (vacuum, rho <= 0, p <= 0, wrong span sizes) live in
// test_exact_riemann_death.cpp.

#include "tcaf/core/ExactRiemannSolver.hpp"
#include "tcaf/core/FloatingPointTraps.hpp"
#include "tcaf/core/IdealGasEOS.hpp"
#include "tcaf/core/Variables.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <iterator>
#include <limits>

namespace {

    using State = std::array<double, tcaf::NVAR>;

    // Tolerances (relative unless the name says otherwise).
    constexpr double TOL_REF = 1e-12;         // solver vs the 60-digit reference
    constexpr double TOL_NEAR_VACUUM = 1e-10; // conditioning floor on p* there is 7.7e-12 (see below)
    constexpr double TOL_ROUNDOFF = 1e-14;    // two code paths for the same quantity

    int failures = 0;
    int checksRun = 0;

    void check(bool ok, const char* what) {
        ++checksRun;
        std::printf("  %s  %s\n", ok ? "pass" : "FAIL", what);
        if (!ok)
            ++failures;
    }

    // Relative closeness, for a reference that is not zero.
    bool near(double got, double ref, double relTol) {
        return std::fabs(got - ref) <= relTol * std::fmax(std::fabs(ref), 1e-300);
    }

    // Absolute closeness, for a reference that is EXACTLY zero (Toro 2's u*, mass and energy
    // flux; every transverse-momentum flux when v = 0). Relative error is undefined there, so
    // the caller supplies the scale: absTol = TOL_REF * (a velocity or flux typical of the case).
    bool nearAbs(double got, double ref, double absTol) {
        return std::fabs(got - ref) <= absTol;
    }

    // One Riemann problem and everything known about its exact solution. gamma = 1.4 throughout.
    struct RiemannReference {
        const char* name;
        State WL, WR;              // primitive, Primitive order: (rho, u_normal, v_transverse, p)
        double pStar, uStar;       // star region
        double rhoStarL, rhoStarR; // star densities either side of the contact
        State flux;                // Godunov flux at S = 0, Conserved order
    };

    // Printed by analysis/riemann_reference.py; 17 significant digits (round-trips to the double).
    // v = 0 in every case here, so every flux[AX1_MOM] is exactly 0.
    constexpr RiemannReference cases[] = {
        {"Toro 1 (Sod)",
         {1.0, 0.0, 0.0, 1.0},
         {0.125, 0.0, 0.0, 0.1},
         3.0313017805064683e-1,
         9.2745262004894994e-1,
         4.2631942817849520e-1,
         2.6557371170530706e-1,
         {3.9539107064191551e-1, 6.6983666246145082e-1, 0.0, 1.1540375173492896e+0}},
        {"Toro 2 (123)",
         {1.0, -2.0, 0.0, 0.4},
         {1.0, 2.0, 0.0, 0.4},
         1.8938734200547635e-3,
         0.0,
         2.1852118206812834e-2,
         2.1852118206812834e-2,
         {0.0, 1.8938734200547635e-3, 0.0, 0.0}},
        {"Toro 3 (blast, left half)",
         {1.0, 0.0, 0.0, 1000.0},
         {1.0, 0.0, 0.0, 0.01},
         4.6089378749138354e+2,
         1.9597451388723052e+1,
         5.7506229847655549e-1,
         5.9992407047962340e+0,
         {1.1269755439881643e+1, 6.8175227188726122e+2, 0.0, 3.3777334290911577e+4}},
        {"Toro 4 (blast, right half)",
         {1.0, 0.0, 0.0, 0.01},
         {1.0, 0.0, 0.0, 100.0},
         4.6095044248867966e+1,
         -6.1963282497870359e+0,
         5.9924168635152249e+0,
         5.7511278978241230e-1,
         {-3.5635876261425943e+0, 6.8176202927326846e+1, 0.0, -1.0680811406442365e+3}},
        {"Toro 5 (shock collision)",
         {5.99924, 19.5975, 0.0, 460.894},
         {5.99242, -6.19633, 0.0, 46.0950},
         1.6916469553991261e+3,
         8.6897744116323809e+0,
         1.4282349951978402e+1,
         3.1042601641619877e+1,
         {1.1757010590000001e+2, 2.7649741503752502e+3, 0.0, 5.4190400950989483e+4}},
        {"sonic left fan (Sod, uL = 0.75)",
         {1.0, 0.75, 0.0, 1.0},
         {0.125, 0.0, 0.0, 0.1},
         4.6629356683985561e-1,
         1.3609055190925576e+0,
         5.7986668748032416e-1,
         3.3970023490190745e-1,
         {8.1095256502388146e-1, 1.5445355710738494e+0, 0.0, 3.0029992255123023e+0}},
        {"sonic right fan (mirror of the above)",
         {0.125, 0.0, 0.0, 0.1},
         {1.0, -0.75, 0.0, 1.0},
         4.6629356683985561e-1,
         -1.3609055190925576e+0,
         3.3970023490190745e-1,
         5.7986668748032416e-1,
         {-8.1095256502388146e-1, 1.5445355710738494e+0, 0.0, -3.0029992255123023e+0}},
    };

    // Near-vacuum regression (found 2026-12-15). uR - uL is 0.99959 of the vacuum budget
    // 2(aL + aR)/(gamma - 1), so p* ~ 1.6e-25. Before the residual (noise-floor) exit, Newton
    // 2-cycled at a relative step of 2.3e-12 > tol and the convergence assert fired. The
    // relative accuracy attainable for p* here is ~7.7e-12, hence TOL_NEAR_VACUUM for this
    // case only. Removing the residual exit makes the Debug assert fire on exactly this case.
    constexpr State nearVacuumWL{2.1925761474283503, -1.5265336447491251, 0.0, 0.048715000564847157};
    constexpr State nearVacuumWR{10.724832241960959, 0.15068998177922044, 0.0, 0.19418791559056967};
    constexpr double nearVacuumPStar = 1.6338384061624261e-25;
    constexpr double nearVacuumUStar = -6.4508796225723188e-1;

    // Flux component names, in Conserved order, for check messages.
    constexpr const char* fluxName[tcaf::NVAR] = {"mass flux", "normal-momentum flux",
                                                  "transverse-momentum flux", "energy flux"};

    // Velocity scale of a Riemann problem: flow speeds plus sound speeds on both sides. Used to
    // turn TOL_REF into an absolute tolerance for velocities (and, times a density, for fluxes).
    double velocityScaleOf(const tcaf::IdealGasEOS& eos, const State& WL, const State& WR) {
        return std::abs(WL[tcaf::AX0_VEL]) + std::abs(WR[tcaf::AX0_VEL]) +
               eos.soundSpeed(WL[tcaf::RHO], WL[tcaf::PRES]) + eos.soundSpeed(WR[tcaf::RHO], WR[tcaf::PRES]);
    }

    // The same state with a different transverse velocity.
    State withTransverse(State W, double v) {
        W[tcaf::AX1_VEL] = v;
        return W;
    }

    // One state seen in a mirror x -> -x: the normal velocity changes sign, the transverse one
    // does not. (The two SIDES also swap; the caller does that.)
    State mirrored(const State& W) {
        return {W[tcaf::RHO], -W[tcaf::AX0_VEL], W[tcaf::AX1_VEL], W[tcaf::PRES]};
    }

    // Physical Euler flux of one state, written out here -- independently of toConserved and of
    // computeFlux -- so check [6] compares two different code paths. termSize is the sum of the
    // magnitudes of the terms in each component: round-off is relative to that, not to the result.
    struct PhysicalFlux {
        State flux;
        State termSize;
    };
    PhysicalFlux physicalFlux(const State& W, double gamma) {
        const double rho = W[tcaf::RHO], u = W[tcaf::AX0_VEL], v = W[tcaf::AX1_VEL], p = W[tcaf::PRES];
        const double E = p / (gamma - 1.0) + 0.5 * rho * (u * u + v * v);
        return {{rho * u, rho * u * u + p, rho * u * v, u * (E + p)},
                {std::fabs(rho * u), rho * u * u + p, std::fabs(rho * u * v), std::fabs(u) * (E + p)}};
    }

    // ------------------------------------------------------------------------------------
    // [1]-[3] Every reference case: star state, star densities, Godunov flux
    // ------------------------------------------------------------------------------------

    void checkReferenceCases(const tcaf::ExactRiemannSolver& solver, const tcaf::IdealGasEOS& eos) {
        std::printf("[1-3] reference cases: p*, u*, rho*L, rho*R, flux at S = 0\n");

        for (auto iter = std::cbegin(cases); iter != std::cend(cases); ++iter) {

            tcaf::ExactRiemannSolver::StarRegionState starState = solver.solveStarRegion(iter->WL, iter->WR);

            const double ref_pStar = iter->pStar;
            const double ref_uStar = iter->uStar;

            char msg[96];

            // [1] p* is never zero (positivity is asserted), so it is always compared relatively.
            std::snprintf(msg, sizeof msg, "%s: p*", iter->name);
            check(near(starState.p, ref_pStar, TOL_REF), msg);

            // Scales of this problem, built from the inputs. An absolute tolerance (for a reference
            // that is exactly zero) is TOL_REF times the size of the terms that cancelled to make
            // the zero, in that quantity's units.
            const double velocityScale = velocityScaleOf(eos, iter->WL, iter->WR);
            const double densityScale = std::fmax(iter->WL[tcaf::RHO], iter->WR[tcaf::RHO]);

            // [1] u* can be exactly zero (Toro 2), where relative error is undefined.
            std::snprintf(msg, sizeof msg, "%s: u*", iter->name);
            if (ref_uStar != 0.0) {
                check(near(starState.u, ref_uStar, TOL_REF), msg);
            } else {
                check(nearAbs(starState.u, ref_uStar, TOL_REF * velocityScale), msg);
            }

            // [2] Star densities: sample just either side of the contact. S = u* lands on the left
            // (riemannSolutionAtS takes S <= u* as left); the next double above u* lands on the
            // right. Both are inside the star region: seen from the contact, the left and right
            // waves move away from it at a finite speed, never within one ulp of it.
            State W{};
            solver.riemannSolutionAtS(iter->WL, iter->WR, starState, starState.u, W);
            std::snprintf(msg, sizeof msg, "%s: rho*L", iter->name);
            check(near(W[tcaf::RHO], iter->rhoStarL, TOL_REF), msg);

            const double justRightOfContact =
                std::nextafter(starState.u, std::numeric_limits<double>::infinity());
            solver.riemannSolutionAtS(iter->WL, iter->WR, starState, justRightOfContact, W);
            std::snprintf(msg, sizeof msg, "%s: rho*R", iter->name);
            check(near(W[tcaf::RHO], iter->rhoStarR, TOL_REF), msg);

            // [3] Godunov flux at S = 0, every component. Whether a component is zero comes from
            // the REFERENCE (trusted), never from the solver's output. Zero references use the
            // flux scale with that component's units: mass rho*c, momentum rho*c^2, energy rho*c^3.
            State F{};
            solver.computeFlux(iter->WL, iter->WR, F);

            const double c = velocityScale;
            const State fluxScale{densityScale * c, densityScale * c * c, densityScale * c * c,
                                  densityScale * c * c * c};
            for (std::size_t k = 0; k < F.size(); ++k) {
                std::snprintf(msg, sizeof msg, "%s: %s", iter->name, fluxName[k]);
                if (iter->flux[k] != 0.0) {
                    check(near(F[k], iter->flux[k], TOL_REF), msg);
                } else {
                    check(nearAbs(F[k], 0.0, TOL_REF * fluxScale[k]), msg);
                }
            }
        }
    }

    // ------------------------------------------------------------------------------------
    // [4] Mirror symmetry
    // ------------------------------------------------------------------------------------

    // x -> -x maps a Riemann problem onto another one: the sides swap and every normal velocity
    // changes sign. Its solution is the mirror image, so p* is unchanged, u* flips, and the flux
    // becomes (-F0, F1, -F2, -F3). Negation is exact in floating point, so == is the right test:
    // any difference at all is a sign or side error. v must be nonzero, or the sign of F2 is
    // never exercised. (== treats -0.0 and +0.0 as equal, which is what we want.)
    //
    // Deliberately strict: this also rejects an implementation that is correct but rounds
    // asymmetrically -- e.g. Toro's one-sided u* = uR + f_R(p*) fails it, while passing [1]-[3].
    // Bit-exact mirror symmetry is what keeps a mirror-symmetric initial state symmetric to the
    // last bit in 2D (the 0.1 gate's symmetry checks), so it is a property of this solver worth
    // freezing, not an accident.
    void checkMirror(const tcaf::ExactRiemannSolver& solver) {
        std::printf("[4] mirror symmetry, compared with ==  (vL = 0.7, vR = -0.3)\n");
        char msg[96];
        for (const auto& c : cases) {
            const State WL = withTransverse(c.WL, 0.7), WR = withTransverse(c.WR, -0.3);
            const State mirrorL = mirrored(WR), mirrorR = mirrored(WL);

            const auto s = solver.solveStarRegion(WL, WR);
            const auto m = solver.solveStarRegion(mirrorL, mirrorR);
            std::snprintf(msg, sizeof msg, "%s: mirror p* == p*, u* == -u*", c.name);
            check(m.p == s.p && m.u == -s.u, msg);

            State F{}, Fm{};
            solver.computeFlux(WL, WR, F);
            solver.computeFlux(mirrorL, mirrorR, Fm);
            std::snprintf(msg, sizeof msg, "%s: mirror flux == (-F0, F1, -F2, -F3)", c.name);
            check(Fm[tcaf::DENS] == -F[tcaf::DENS] && Fm[tcaf::AX0_MOM] == F[tcaf::AX0_MOM] &&
                      Fm[tcaf::AX1_MOM] == -F[tcaf::AX1_MOM] && Fm[tcaf::ENERGY] == -F[tcaf::ENERGY],
                  msg);
        }
    }

    // ------------------------------------------------------------------------------------
    // [5] The transverse velocity is a passive scalar
    // ------------------------------------------------------------------------------------

    // v rides along with the gas and jumps only at the contact. So adding v must leave the
    // wave structure untouched (p*, u*, mass and normal-momentum flux bit-identical), carry
    // momentum rho*u*v with the v of the side S = 0 falls on, and add exactly that gas's
    // transverse kinetic energy to the energy flux: mass flux * v^2 / 2.
    void checkPassiveTransverse(const tcaf::ExactRiemannSolver& solver) {
        std::printf("[5] transverse velocity is passive  (vL = 0.7, vR = -0.3)\n");
        constexpr double vL = 0.7, vR = -0.3; // different magnitudes: a side mix-up changes v^2 too
        char msg[96];
        for (const auto& c : cases) {
            const State WL = withTransverse(c.WL, vL), WR = withTransverse(c.WR, vR);

            const auto s0 = solver.solveStarRegion(c.WL, c.WR);
            const auto sv = solver.solveStarRegion(WL, WR);
            std::snprintf(msg, sizeof msg, "%s: p*, u* unchanged by v (==)", c.name);
            check(sv.p == s0.p && sv.u == s0.u, msg);

            State F0{}, Fv{};
            solver.computeFlux(c.WL, c.WR, F0);
            solver.computeFlux(WL, WR, Fv);
            std::snprintf(msg, sizeof msg, "%s: mass, normal-momentum flux unchanged by v (==)", c.name);
            check(Fv[tcaf::DENS] == F0[tcaf::DENS] && Fv[tcaf::AX0_MOM] == F0[tcaf::AX0_MOM], msg);

            const double vK = (0.0 <= s0.u) ? vL : vR; // S = 0 is left of the contact when 0 <= u*
            std::snprintf(msg, sizeof msg, "%s: transverse-momentum flux = mass flux * v(side of S=0)",
                          c.name);
            check(near(Fv[tcaf::AX1_MOM], Fv[tcaf::DENS] * vK, TOL_ROUNDOFF), msg);

            const double energyGain = Fv[tcaf::ENERGY] - F0[tcaf::ENERGY];
            std::snprintf(msg, sizeof msg, "%s: energy flux gains mass flux * v^2 / 2", c.name);
            check(nearAbs(energyGain, Fv[tcaf::DENS] * 0.5 * vK * vK,
                          TOL_ROUNDOFF * (std::fabs(Fv[tcaf::ENERGY]) + std::fabs(F0[tcaf::ENERGY]))),
                  msg);
        }
    }

    // ------------------------------------------------------------------------------------
    // [6] Consistency: identical states give the physical flux
    // ------------------------------------------------------------------------------------

    // With W_L = W_R = W there are no waves, so the Godunov flux must be the physical flux F(W)
    // -- Toro's consistency condition. Exact in principle; the tolerance only absorbs the two
    // code paths rounding differently. Cases cover u > 0, u < 0, u = 0, and supersonic flow in
    // both directions (where S = 0 lies outside every wave).
    void checkConsistency(const tcaf::ExactRiemannSolver& solver, double gamma) {
        std::printf("[6] consistency: computeFlux(W, W) = physical flux of W\n");
        struct Uniform {
            const char* name;
            State W;
        };
        constexpr Uniform states[] = {
            {"subsonic, u > 0", {1.0, 0.5, 0.7, 1.0}},
            {"subsonic, u < 0", {0.125, -0.3, 0.2, 0.1}},
            {"at rest, u = 0", {1.0e-3, 0.0, 1.0, 1.0e-4}},
            {"supersonic, u > a", {2.0, 3.0, -1.0, 0.5}},
            {"supersonic, u < -a", {5.99924, -19.5975, 3.0, 460.894}},
        };
        char msg[96];
        for (const auto& s : states) {
            State F{};
            solver.computeFlux(s.W, s.W, F);
            const PhysicalFlux phys = physicalFlux(s.W, gamma);
            for (std::size_t k = 0; k < F.size(); ++k) {
                std::snprintf(msg, sizeof msg, "%s: %s", s.name, fluxName[k]);
                check(nearAbs(F[k], phys.flux[k], TOL_ROUNDOFF * phys.termSize[k]), msg);
            }
        }
    }

    // ------------------------------------------------------------------------------------
    // [7] Galilean invariance
    // ------------------------------------------------------------------------------------

    // Moving the observer at speed -w adds w to every velocity. The pressure equation depends on
    // velocities only through uR - uL, so p* must not change and u* must shift by exactly w.
    // A solver that used u where it should use the jump in u fails here. Shifted inputs like
    // 19.5975 + 0.5 round, so this compares at TOL_REF, not with ==.
    void checkGalilean(const tcaf::ExactRiemannSolver& solver, const tcaf::IdealGasEOS& eos) {
        std::printf("[7] Galilean shift: uL, uR -> uL + w, uR + w\n");
        constexpr double shifts[] = {0.5, -3.0};
        char msg[96];
        for (const auto& c : cases) {
            const auto s = solver.solveStarRegion(c.WL, c.WR);
            const double velocityScale = velocityScaleOf(eos, c.WL, c.WR);
            for (const double w : shifts) {
                State WL = c.WL, WR = c.WR;
                WL[tcaf::AX0_VEL] += w;
                WR[tcaf::AX0_VEL] += w;
                const auto sw = solver.solveStarRegion(WL, WR);
                std::snprintf(msg, sizeof msg, "%s, w = %+.1f: p* unchanged", c.name, w);
                check(near(sw.p, s.p, TOL_REF), msg);
                std::snprintf(msg, sizeof msg, "%s, w = %+.1f: u* shifted by w", c.name, w);
                check(nearAbs(sw.u, s.u + w, TOL_REF * (velocityScale + std::fabs(w))), msg);
            }
        }
    }

    // ------------------------------------------------------------------------------------
    // [8] Near-vacuum regression
    // ------------------------------------------------------------------------------------

    // The case that made Newton 2-cycle before the residual exit (see nearVacuumWL above). In
    // Debug, the convergence assert inside solveStarRegion is the real guard: delete the
    // residual exit and the assert fires here. p* is compared at its conditioning limit; u* is
    // well conditioned (it depends on p* only through (p*/pK)^z, z = 1/7), so TOL_REF holds.
    void checkNearVacuum(const tcaf::ExactRiemannSolver& solver) {
        std::printf("[8] near-vacuum regression (uR - uL = 0.99959 of the vacuum budget)\n");
        const auto s = solver.solveStarRegion(nearVacuumWL, nearVacuumWR);
        check(near(s.p, nearVacuumPStar, TOL_NEAR_VACUUM), "near vacuum: p* = 1.63e-25, to TOL_NEAR_VACUUM");
        check(near(s.u, nearVacuumUStar, TOL_REF), "near vacuum: u*, to TOL_REF");
    }

    void runChecks(const tcaf::ExactRiemannSolver& solver, const tcaf::IdealGasEOS& eos) {
        checkReferenceCases(solver, eos);      // [1]-[3]
        checkMirror(solver);                   // [4]
        checkPassiveTransverse(solver);        // [5]
        checkConsistency(solver, eos.gamma()); // [6]
        checkGalilean(solver, eos);            // [7]
        checkNearVacuum(solver);               // [8]
    }

} // namespace

int main() {
    tcaf::enableFloatingPointTraps(); // Debug: the first NaN/inf stops the run at the line that made it

    // Line-buffer stdout. Under CTest stdout is a pipe, which is fully buffered, and an assert's
    // abort() discards the buffer -- the log would lose the checks that ran before the assert,
    // exactly the lines that say where it fired.
    std::setvbuf(stdout, nullptr, _IOLBF, 0);

    const tcaf::IdealGasEOS eos(1.4); // every reference above is gamma = 1.4
    const tcaf::ExactRiemannSolver solver(eos);

    runChecks(solver, eos);

    // A test that checks nothing must not pass.
    if (checksRun == 0) {
        std::printf("  FAIL  no checks ran\n");
        ++failures;
    }
    std::printf("\n%s: %d failure(s) in %d check(s)\n",
                failures == 0 ? "EXACT RIEMANN TEST PASSED" : "EXACT RIEMANN TEST FAILED", failures,
                checksRun);
    return failures == 0 ? 0 : 1;
}
