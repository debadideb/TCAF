// ExactRiemannSolver "death tests": each case makes ONE illegal call that a specific assert must
// reject. Same mechanism as test_grid_death.cpp (see the comment there): a SIGABRT handler
// turns the abort into a normal exit, and CTest's PASS_REGULAR_EXPRESSION checks that the
// printed assert text names the RIGHT condition. A different assert firing, or none, fails.
//
// Usage:  test_exact_riemann_death <case-name>     (one CTest entry per case, see tests/CMakeLists.txt)
//
// Floating-point traps are ON here (unlike the Grid death tests). So a case passes only if its
// assert fires BEFORE any NaN/inf is made: rho = 0 must be rejected before soundSpeed divides
// by it. A trap would kill the process with SIGFPE, which CTest reports as a failure.
//
// Release builds compile asserts out (NDEBUG): exit 77, reported as "Skipped".

#include "tcaf/core/ExactRiemannSolver.hpp"
#include "tcaf/core/FloatingPointTraps.hpp"
#include "tcaf/core/IdealGasEOS.hpp"
#include "tcaf/core/Variables.hpp"

#include <array>
#include <csignal>
#include <cstdio>
#include <cstdlib>
#include <string_view>

namespace {

    // Runs inside a signal handler, so it may only call async-signal-safe functions: _Exit is one.
    extern "C" void exitOnAbort(int) {
        std::_Exit(0);
    }

    using State = std::array<double, tcaf::NVAR>;
    using Short = std::array<double, tcaf::NVAR - 1>; // one entry short: a span-size violation

    constexpr State sodL{1.0, 0.0, 0.0, 1.0};
    constexpr State sodR{0.125, 0.0, 0.0, 0.1};

} // namespace

int main(int argc, char** argv) {
#ifdef NDEBUG
    std::puts("asserts compiled out (NDEBUG): nothing to test");
    return 77;
#endif
    if (argc != 2) {
        std::fputs("usage: test_exact_riemann_death <case-name>\n", stderr);
        return 2;
    }
    tcaf::enableFloatingPointTraps();
    std::signal(SIGABRT, exitOnAbort);
    const std::string_view c = argv[1];

    const tcaf::IdealGasEOS eos(1.4);
    const tcaf::ExactRiemannSolver solver(eos);
    State F{};

    // --- physically inadmissible inputs, through the production entry point computeFlux ---
    // Vacuum: uR - uL = 20 exceeds the budget 2(aL + aR)/(gamma - 1) = 11.8 (a = sqrt(1.4)).
    if (c == "vacuum_generated")
        solver.computeFlux(State{1.0, -10.0, 0.0, 1.0}, State{1.0, 10.0, 0.0, 1.0}, F);
    else if (c == "rho_left_zero")
        solver.computeFlux(State{0.0, 0.0, 0.0, 1.0}, sodR, F);
    else if (c == "rho_right_negative")
        solver.computeFlux(sodL, State{-0.125, 0.0, 0.0, 0.1}, F);
    else if (c == "p_left_zero")
        solver.computeFlux(State{1.0, 0.0, 0.0, 0.0}, sodR, F);
    else if (c == "p_right_negative")
        solver.computeFlux(sodL, State{0.125, 0.0, 0.0, -0.1}, F);

    // --- span sizes: one entry short, for each span the solver receives ---
    else if (c == "WL_wrong_size")
        (void)solver.solveStarRegion(Short{1.0, 0.0, 1.0}, sodR);
    else if (c == "WR_wrong_size")
        (void)solver.solveStarRegion(sodL, Short{0.125, 0.0, 0.1});
    else if (c == "W_wrong_size") {
        Short W{};
        solver.riemannSolutionAtS(sodL, sodR, solver.solveStarRegion(sodL, sodR), 0.0, W);
    } else if (c == "F_wrong_size") {
        Short shortF{};
        solver.computeFlux(sodL, sodR, shortF);
    }

    else {
        std::fprintf(stderr, "unknown case '%s'\n", argv[1]);
        return 2;
    }

    // Reaching this line means the illegal call was ACCEPTED: no assert fired.
    std::printf("NO ASSERT FIRED for case '%s'\n", argv[1]);
    return 1;
}
