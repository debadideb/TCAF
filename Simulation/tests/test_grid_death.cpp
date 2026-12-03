// Grid "death tests": each case makes ONE illegal call that a specific assert must reject.
//
// Usage:  test_grid_death <case-name>     (one CTest entry per case, see tests/CMakeLists.txt)
//
// Why the SIGABRT handler: a failing assert prints its message, then calls abort(). CTest
// reports a process killed by abort() as "Exception" -- a FAILURE -- even when the test is
// marked WILL_FAIL or has PASS_REGULAR_EXPRESSION set (checked with CTest 4.5.1). So the
// handler turns the abort into a normal exit, and CTest's PASS_REGULAR_EXPRESSION then
// checks that the printed assert text names the RIGHT condition. A different assert firing,
// or none at all, fails the test.
//
// Release builds compile asserts out (NDEBUG), so there is nothing to test: exit 77, which
// CTest reports as "Skipped" (SKIP_RETURN_CODE 77).

#include "tcaf/core/Grid.hpp"

#include <csignal>
#include <cstdio>
#include <cstdlib>
#include <string_view>

namespace {

    // Runs inside a signal handler, so it may only call async-signal-safe functions: _Exit is one.
    extern "C" void exitOnAbort(int) {
        std::_Exit(0);
    }

    using tcaf::Geometry;
    using tcaf::Grid;

    // Lopsided legal grid for the index-map cases: M0 = 7, M1 = 4, so the four row/column
    // lengths 7, 4, 8, 5 all differ and an axis mix-up cannot hide.
    Grid lopsided() {
        return Grid(Geometry::Cartesian, {0.0, 1.0, 5}, {0.0, 1.0, 2}, 1);
    }

} // namespace

int main(int argc, char** argv) {
#ifdef NDEBUG
    std::puts("asserts compiled out (NDEBUG): nothing to test");
    return 77;
#endif
    if (argc != 2) {
        std::fputs("usage: test_grid_death <case-name>\n", stderr);
        return 2;
    }
    std::signal(SIGABRT, exitOnAbort);
    const std::string_view c = argv[1];

    // --- constructor: illegal axis specifications ---
    if (c == "ctor_ax0_no_cells")
        Grid(Geometry::Cartesian, {0.0, 1.0, 0}, {0.0, 1.0, 4}, 2);
    else if (c == "ctor_ax1_no_cells")
        Grid(Geometry::Cartesian, {0.0, 1.0, 4}, {0.0, 1.0, 0}, 2);
    else if (c == "ctor_ax0_max_below_min")
        Grid(Geometry::Cartesian, {1.0, 0.0, 4}, {0.0, 1.0, 4}, 2);
    else if (c == "ctor_ax1_max_equals_min")
        Grid(Geometry::Cartesian, {0.0, 1.0, 4}, {1.0, 1.0, 4}, 2);
    else if (c == "ctor_cylindrical_negative_R")
        Grid(Geometry::Cylindrical, {-1.0, 1.0, 4}, {0.0, 1.0, 4}, 2);

    // --- index maps: first index past the end, in i and in j (lopsided: M0 = 7, M1 = 4) ---
    else if (c == "cellIndex_i_past_end")
        (void)lopsided().cellIndex(7, 0);
    else if (c == "cellIndex_j_past_end")
        (void)lopsided().cellIndex(0, 4);
    else if (c == "ax0FaceIndex_i_past_end")
        (void)lopsided().ax0FaceIndex(8, 0);
    else if (c == "ax0FaceIndex_j_past_end")
        (void)lopsided().ax0FaceIndex(0, 4);
    else if (c == "ax1FaceIndex_i_past_end")
        (void)lopsided().ax1FaceIndex(7, 0);
    else if (c == "ax1FaceIndex_j_past_end")
        (void)lopsided().ax1FaceIndex(0, 5);

    else {
        std::fprintf(stderr, "unknown case '%s'\n", argv[1]);
        return 2;
    }

    // Reaching this line means the illegal call was ACCEPTED: no assert fired.
    std::printf("NO ASSERT FIRED for case '%s'\n", argv[1]);
    return 1;
}
