// Item 7 kernel "death tests": each case makes ONE illegal call that a specific assert must
// reject. Same mechanism as test_exact_riemann_death.cpp: a SIGABRT handler turns the abort into
// a normal exit, and CTest's PASS_REGULAR_EXPRESSION checks that the printed assert text names
// the RIGHT condition. A different assert firing, or none, fails.
//
// Usage:  test_flux_kernel_death <case-name>     (one CTest entry per case, see tests/CMakeLists.txt)
//
// Floating-point traps are ON. Every case below must be rejected before any arithmetic on the
// state, so a trap firing first would also fail the test.
//
// Release builds compile asserts out (NDEBUG): exit 77, reported as "Skipped".

#include "tcaf/core/ExactRiemannSolver.hpp"
#include "tcaf/core/FloatingPointTraps.hpp"
#include "tcaf/core/GodunovFirstOrder.hpp"
#include "tcaf/core/IdealGasEOS.hpp"
#include "tcaf/core/MeshSpec.hpp"
#include "tcaf/core/PiecewiseConstant.hpp"
#include "tcaf/core/Variables.hpp"

#include <csignal>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <span>
#include <string_view>
#include <vector>

namespace {

    // Runs inside a signal handler, so it may only call async-signal-safe functions: _Exit is one.
    extern "C" void exitOnAbort(int) {
        std::_Exit(0);
    }

    using tcaf::NVAR;

    // A legal row: N = 6 physical cells, nghost = 2, Sod-left state everywhere. Each case breaks
    // exactly one thing about it.
    constexpr std::size_t N = 6;
    constexpr std::size_t NG = 2;

    std::vector<double> uniformCells(std::size_t nCells) {
        std::vector<double> W(nCells * NVAR);
        for (std::size_t s = 0; s < nCells; ++s) {
            W[s * NVAR + tcaf::RHO] = 1.0;
            W[s * NVAR + tcaf::PRES] = 1.0;
        }
        return W;
    }

} // namespace

int main(int argc, char** argv) {
#ifdef NDEBUG
    std::puts("asserts compiled out (NDEBUG): nothing to test");
    return 77;
#endif
    if (argc != 2) {
        std::fputs("usage: test_flux_kernel_death <case-name>\n", stderr);
        return 2;
    }
    tcaf::enableFloatingPointTraps();
    std::signal(SIGABRT, exitOnAbort);
    const std::string_view c = argv[1];

    const tcaf::IdealGasEOS eos(1.4);
    const tcaf::ExactRiemannSolver solver(eos);
    const tcaf::PiecewiseConstant pc;

    std::vector<double> W = uniformCells(N + 2 * NG);
    std::vector<double> widths(N + 2 * NG, 0.25);
    std::vector<double> WL((N + 1) * NVAR), WR((N + 1) * NVAR), F((N + 1) * NVAR);
    const tcaf::MeshSpec mesh{N, NG, widths};

    // --- PiecewiseConstant::computeFaceStates ---
    if (c == "pc_no_ghosts") { // nghost = 0: face 0 would read cell slot -1
        std::vector<double> W0 = uniformCells(N);
        std::vector<double> widths0(N, 0.25);
        pc.computeFaceStates(W0, tcaf::MeshSpec{N, 0, widths0}, WL, WR);
    } else if (c == "pc_W_one_cell_short") {
        pc.computeFaceStates(std::span<const double>(W).first(W.size() - NVAR), mesh, WL, WR);
    } else if (c == "pc_widths_one_short") {
        std::vector<double> shortWidths(N + 2 * NG - 1, 0.25);
        pc.computeFaceStates(W, tcaf::MeshSpec{N, NG, shortWidths}, WL, WR);
    } else if (c == "pc_WL_one_face_short") {
        pc.computeFaceStates(W, mesh, std::span<double>(WL).first(N * NVAR), WR);
    } else if (c == "pc_WR_one_face_short") {
        pc.computeFaceStates(W, mesh, WL, std::span<double>(WR).first(N * NVAR));
    }

    // --- GodunovFirstOrder ---
    else if (c == "godunov_zero_cells") {
        tcaf::GodunovFirstOrder scheme(pc, solver, 0);
    } else if (c == "godunov_wrong_axis") { // a 6-cell row handed to the 7-cell scheme
        tcaf::GodunovFirstOrder scheme(pc, solver, N + 1);
        scheme.computeFaceFluxes(W, mesh, 0.0, F);
    } else if (c == "godunov_F_one_face_short") {
        tcaf::GodunovFirstOrder scheme(pc, solver, N);
        scheme.computeFaceFluxes(W, mesh, 0.0, std::span<double>(F).first(N * NVAR));
    } else if (c == "godunov_no_ghosts") { // must reach the reconstruction's ghost assert
        std::vector<double> W0 = uniformCells(N);
        std::vector<double> widths0(N, 0.25);
        tcaf::GodunovFirstOrder scheme(pc, solver, N);
        scheme.computeFaceFluxes(W0, tcaf::MeshSpec{N, 0, widths0}, 0.0, F);
    } else {
        std::fprintf(stderr, "unknown case '%s'\n", argv[1]);
        return 2;
    }

    // Reaching this line means the illegal call was ACCEPTED: no assert fired.
    std::printf("NO ASSERT FIRED for case '%s'\n", argv[1]);
    return 1;
}
