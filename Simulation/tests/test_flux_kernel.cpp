// The 1D kernel: PiecewiseConstant (reconstruction) + GodunovFirstOrder (flux scheme), run on one
// whole row (axis-0 sweep) or column (axis-1 sweep) of cells. Subphase 0.1, item 7.
//
// What each check family can see:
//   [1] PiecewiseConstant on self-addressing data: W slot s, component k holds 10*s + k, and the
//       outputs are pre-filled with -1. A wrong slot, a missing NVAR stride or a short loop then
//       shows at EVERY face, and the wrong value says where it came from. Sod data cannot do
//       this: a one-slot shift is wrong at the jump face only (1 face in 101).
//   [2] GodunovFirstOrder on a Sod row against the 60-digit reference flux: the physics answer.
//       Faces 0-49 and 51-100 are uniform problems, so F there is the state's own flux.
//   [3] GodunovFirstOrder on rows where every cell differs: each face's F must EQUAL (==) a direct
//       ExactRiemannSolver call on that face's two cells, with the cells picked out here, by an
//       index computation independent of the kernel's. Bit-identical, because both run the same
//       solver code on the same doubles.
//   [4] getRequiredGhosts is delegated, not hard-coded: 1 with PiecewiseConstant, 2 with a
//       stand-in reconstruction that needs 2.
//   [5] One scheme object per axis (DECISIONS 2026-12-20, option b), both sharing one
//       reconstruction and one solver, called alternately on lopsided sizes (7 and 3 cells):
//       each must use its own scratch.
//
// Every case uses unequal N and nghost values (and N = 1), so N, N + 1, nghost and N + 2*nghost
// all differ. The data in [3] and [5] has u > 0, u < 0 and v != 0.
//
// Sod reference flux: analysis/riemann_reference.py (Python Decimal, 80 digits), 17 significant
// digits. Measured when frozen (2026-12-21, clang 22 + gcc 16): face 50 within 2.2e-16.
//
// Rejected inputs (too few ghosts, wrong sizes, wrong-axis scheme) live in
// test_flux_kernel_death.cpp.

#include "tcaf/core/ExactRiemannSolver.hpp"
#include "tcaf/core/FloatingPointTraps.hpp"
#include "tcaf/core/GodunovFirstOrder.hpp"
#include "tcaf/core/IdealGasEOS.hpp"
#include "tcaf/core/MeshSpec.hpp"
#include "tcaf/core/PiecewiseConstant.hpp"
#include "tcaf/core/Variables.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <iterator>
#include <span>
#include <vector>

namespace {

    using tcaf::NVAR;
    using State = std::array<double, NVAR>;

    constexpr double TOL_REF = 1e-12; // kernel vs the 60-digit reference (same policy as item 6)
    constexpr double FILL = -1.0;     // written into every output first; no correct value equals it

    int failures = 0;
    int checksRun = 0;

    void check(bool ok, const char* what) {
        ++checksRun;
        std::printf("  %s  %s\n", ok ? "pass" : "FAIL", what);
        if (!ok)
            ++failures;
    }

    bool near(double got, double ref, double relTol) {
        return std::fabs(got - ref) <= relTol * std::fmax(std::fabs(ref), 1e-300);
    }

    bool nearAbs(double got, double ref, double absTol) {
        return std::fabs(got - ref) <= absTol;
    }

    // One row or column, sized for (N, nghost). widths are never read by either class (only
    // their count is asserted), so they are all 0.25 -- never 1.
    struct Row {
        std::size_t N, nghost;
        std::vector<double> W, widths, F;
        Row(std::size_t n, std::size_t ng)
            : N(n), nghost(ng), W((n + 2 * ng) * NVAR), widths(n + 2 * ng, 0.25), F((n + 1) * NVAR, FILL) {}
        tcaf::MeshSpec mesh() const { return tcaf::MeshSpec{N, nghost, widths}; }
        std::size_t nCells() const { return N + 2 * nghost; }
    };

    // Self-addressing data for [1]: the value names its own slot and component.
    void fillSelfAddressing(Row& row) {
        for (std::size_t s = 0; s < row.nCells(); ++s)
            for (std::size_t k = 0; k < NVAR; ++k)
                row.W[s * NVAR + k] = 10.0 * static_cast<double>(s) + static_cast<double>(k);
    }

    // Physical data for [3] and [5]: every cell different; rho, p > 0; u of both signs; v != 0.
    // |u| <= 0.8 and a >= 0.6 everywhere, far from the vacuum condition.
    void fillDistinctPhysical(Row& row, double phase) {
        for (std::size_t s = 0; s < row.nCells(); ++s) {
            const double x = static_cast<double>(s) + phase;
            row.W[s * NVAR + tcaf::RHO] = 1.0 + 0.37 * x + 0.05 * std::sin(3.1 * x);
            row.W[s * NVAR + tcaf::AX0_VEL] = 0.8 * std::sin(1.7 * x);
            row.W[s * NVAR + tcaf::AX1_VEL] = 0.3 * std::cos(2.3 * x);
            row.W[s * NVAR + tcaf::PRES] = 0.5 + 0.21 * x + 0.1 * std::cos(1.3 * x);
        }
    }

    // A reconstruction that needs 2 ghosts, for [4]. Its face states are never used.
    class TwoGhostStandIn final : public tcaf::ReconstructionScheme {
    public:
        void computeFaceStates(std::span<const double>, const tcaf::MeshSpec&, std::span<double>,
                               std::span<double>) const override {}
        std::size_t getRequiredGhosts() const override { return 2; }
    };

    // ------------------------------------------------------------------------------------
    // [1] PiecewiseConstant: WL[j] = cell slot j + nghost - 1, WR[j] = cell slot j + nghost
    // ------------------------------------------------------------------------------------

    void checkPiecewiseConstant(const tcaf::PiecewiseConstant& pc) {
        std::printf("[1] PiecewiseConstant on self-addressing data (W slot s, component k = 10s + k)\n");
        const tcaf::ReconstructionScheme& recon = pc; // called the way GodunovFirstOrder calls it
        check(recon.getRequiredGhosts() == 1, "getRequiredGhosts() == 1");

        constexpr std::size_t sizes[][2] = {{3, 2}, {5, 1}, {1, 3}, {100, 2}};
        char msg[160];
        for (auto iter = std::begin(sizes); iter != std::end(sizes); ++iter) {
            Row row((*iter)[0], (*iter)[1]);
            fillSelfAddressing(row);
            std::vector<double> WL((row.N + 1) * NVAR, FILL), WR((row.N + 1) * NVAR, FILL);
            recon.computeFaceStates(row.W, row.mesh(), WL, WR);

            std::size_t badL = 0, badR = 0;
            for (std::size_t j = 0; j <= row.N; ++j)
                for (std::size_t k = 0; k < NVAR; ++k) {
                    badL += !(WL[j * NVAR + k] == row.W[(j + row.nghost - 1) * NVAR + k]);
                    badR += !(WR[j * NVAR + k] == row.W[(j + row.nghost) * NVAR + k]);
                }
            std::snprintf(msg, sizeof msg,
                          "N = %zu, nghost = %zu: all %zu WL values == cell slot j + nghost - 1", row.N,
                          row.nghost, WL.size());
            check(badL == 0, msg);
            std::snprintf(msg, sizeof msg, "N = %zu, nghost = %zu: all %zu WR values == cell slot j + nghost",
                          row.N, row.nghost, WR.size());
            check(badR == 0, msg);
        }
    }

    // ------------------------------------------------------------------------------------
    // [2] GodunovFirstOrder on a Sod row vs the 60-digit reference
    // ------------------------------------------------------------------------------------

    void checkGodunovSod(const tcaf::PiecewiseConstant& pc, const tcaf::ExactRiemannSolver& solver,
                         const tcaf::IdealGasEOS& eos) {
        std::printf("[2] GodunovFirstOrder, Sod row: N = 100, nghost = 2, jump at physical face 50\n");
        constexpr State sodL{1.0, 0.0, 0.0, 1.0};
        constexpr State sodR{0.125, 0.0, 0.0, 0.1};
        constexpr State fluxL{0.0, 1.0, 0.0, 0.0}; // at rest: only the pressure survives
        constexpr State fluxR{0.0, 0.1, 0.0, 0.0};
        constexpr State flux50{3.9539107064191551e-1, 6.6983666246145082e-1, 0.0, 1.1540375173492896e+0};

        Row row(100, 2);
        for (std::size_t s = 0; s < row.nCells(); ++s) { // ghosts copy the edge cells
            const State& w = s < row.nghost + row.N / 2 ? sodL : sodR;
            for (std::size_t k = 0; k < NVAR; ++k)
                row.W[s * NVAR + k] = w[k];
        }
        tcaf::GodunovFirstOrder scheme(pc, solver, row.N);
        tcaf::FluxScheme& flux = scheme; // the way the sweep driver will hold it
        flux.computeFaceFluxes(row.W, row.mesh(), 1e-3, row.F);

        // Zero references get an absolute tolerance in that component's units (item 6 policy):
        // mass rho*c, momentum rho*c^2, energy rho*c^3, from this problem's own scales.
        const double c = std::fabs(sodL[tcaf::AX0_VEL]) + std::fabs(sodR[tcaf::AX0_VEL]) +
                         eos.soundSpeed(sodL[tcaf::RHO], sodL[tcaf::PRES]) +
                         eos.soundSpeed(sodR[tcaf::RHO], sodR[tcaf::PRES]);
        const double rho = std::fmax(sodL[tcaf::RHO], sodR[tcaf::RHO]);
        const State fluxScale{rho * c, rho * c * c, rho * c * c, rho * c * c * c};
        auto matches = [&](std::size_t j, const State& ref) {
            bool ok = true;
            for (std::size_t k = 0; k < NVAR; ++k) {
                const double got = row.F[j * NVAR + k];
                ok = ok &&
                     (ref[k] != 0.0 ? near(got, ref[k], TOL_REF) : nearAbs(got, 0.0, TOL_REF * fluxScale[k]));
            }
            return ok;
        };

        std::size_t badLeft = 0, badRight = 0;
        for (std::size_t j = 0; j < 50; ++j)
            badLeft += !matches(j, fluxL);
        for (std::size_t j = 51; j <= row.N; ++j)
            badRight += !matches(j, fluxR);
        check(badLeft == 0, "faces 0-49: left-state flux (0, 1, 0, 0)");
        check(matches(50, flux50), "face 50: the Sod interface flux, to TOL_REF");
        check(badRight == 0, "faces 51-100: right-state flux (0, 0.1, 0, 0)");
    }

    // ------------------------------------------------------------------------------------
    // [3] GodunovFirstOrder on rows where every cell differs, vs direct solver calls
    // ------------------------------------------------------------------------------------

    // Number of values in row.F that differ from a direct solver call on that face's two cells.
    std::size_t countMismatches(const Row& row, const tcaf::ExactRiemannSolver& solver) {
        const std::span<const double> cells(row.W);
        State expect{};
        std::size_t bad = 0;
        for (std::size_t j = 0; j <= row.N; ++j) {
            solver.computeFlux(cells.subspan((j + row.nghost - 1) * NVAR, NVAR),
                               cells.subspan((j + row.nghost) * NVAR, NVAR), expect);
            for (std::size_t k = 0; k < NVAR; ++k)
                bad += !(row.F[j * NVAR + k] == expect[k]);
        }
        return bad;
    }

    void checkGodunovDistinct(const tcaf::PiecewiseConstant& pc, const tcaf::ExactRiemannSolver& solver) {
        std::printf("[3] GodunovFirstOrder, every cell different: F == direct solver call, face by face\n");
        constexpr std::size_t sizes[][2] = {{7, 2}, {100, 2}, {5, 1}, {1, 3}};
        char msg[160];
        for (auto iter = std::begin(sizes); iter != std::end(sizes); ++iter) {
            Row row((*iter)[0], (*iter)[1]);
            fillDistinctPhysical(row, 0.0);
            tcaf::GodunovFirstOrder scheme(pc, solver, row.N);
            tcaf::FluxScheme& flux = scheme;
            flux.computeFaceFluxes(row.W, row.mesh(), 1e-3, row.F);
            std::snprintf(msg, sizeof msg, "N = %zu, nghost = %zu: all %zu flux values == direct solver call",
                          row.N, row.nghost, row.F.size());
            check(countMismatches(row, solver) == 0, msg);
        }
    }

    // ------------------------------------------------------------------------------------
    // [4] getRequiredGhosts is delegated to the reconstruction
    // ------------------------------------------------------------------------------------

    void checkGhostDelegation(const tcaf::PiecewiseConstant& pc, const tcaf::ExactRiemannSolver& solver) {
        std::printf("[4] GodunovFirstOrder::getRequiredGhosts asks its reconstruction\n");
        const TwoGhostStandIn standIn;
        tcaf::GodunovFirstOrder withPC(pc, solver, 10);
        tcaf::GodunovFirstOrder withStandIn(standIn, solver, 10);
        const tcaf::FluxScheme& a = withPC;
        const tcaf::FluxScheme& b = withStandIn;
        check(a.getRequiredGhosts() == 1, "built with PiecewiseConstant: 1");
        check(b.getRequiredGhosts() == 2, "built with a 2-ghost reconstruction: 2");
    }

    // ------------------------------------------------------------------------------------
    // [5] One scheme per axis, shared reconstruction and solver, called alternately
    // ------------------------------------------------------------------------------------

    void checkTwoAxes(const tcaf::PiecewiseConstant& pc, const tcaf::ExactRiemannSolver& solver) {
        std::printf("[5] Row scheme (7 cells) and column scheme (3 cells), called alternately\n");
        tcaf::GodunovFirstOrder rowScheme(pc, solver, 7);
        tcaf::GodunovFirstOrder colScheme(pc, solver, 3);
        constexpr double phases[] = {0.0, 0.5, 1.0, 1.5};
        char msg[160];
        int call = 0;
        for (auto iter = std::begin(phases); iter != std::end(phases); ++iter, ++call) {
            const bool isRow = call % 2 == 0;
            Row row(isRow ? 7 : 3, 2);
            fillDistinctPhysical(row, *iter);
            tcaf::FluxScheme& flux =
                isRow ? static_cast<tcaf::FluxScheme&>(rowScheme) : static_cast<tcaf::FluxScheme&>(colScheme);
            flux.computeFaceFluxes(row.W, row.mesh(), 1e-3, row.F);
            std::snprintf(msg, sizeof msg, "call %d (%s scheme): all %zu flux values == direct solver call",
                          call + 1, isRow ? "row" : "column", row.F.size());
            check(countMismatches(row, solver) == 0, msg);
        }
    }

} // namespace

int main() {
    tcaf::enableFloatingPointTraps(); // Debug: the first NaN/inf stops the run at the line that made it

    // Line-buffer stdout: under CTest an abort() discards a fully buffered pipe, losing the lines
    // that say where it fired.
    std::setvbuf(stdout, nullptr, _IOLBF, 0);

    const tcaf::IdealGasEOS eos(1.4); // the Sod reference is gamma = 1.4
    const tcaf::ExactRiemannSolver solver(eos);
    const tcaf::PiecewiseConstant pc;

    checkPiecewiseConstant(pc);       // [1]
    checkGodunovSod(pc, solver, eos); // [2]
    checkGodunovDistinct(pc, solver); // [3]
    checkGhostDelegation(pc, solver); // [4]
    checkTwoAxes(pc, solver);         // [5]

    // A test that checks nothing must not pass.
    if (checksRun == 0) {
        std::printf("  FAIL  no checks ran\n");
        ++failures;
    }
    std::printf("\n%s: %d failure(s) in %d check(s)\n",
                failures == 0 ? "FLUX KERNEL TEST PASSED" : "FLUX KERNEL TEST FAILED", failures, checksRun);
    return failures == 0 ? 0 : 1;
}
