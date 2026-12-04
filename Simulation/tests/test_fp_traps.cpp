// Floating-point trap tests (Subphase 0.1 tooling; PLAN toolchain note 6).
//
// Usage:  test_fp_traps <case>     (one CTest entry per case, see tests/CMakeLists.txt)
//
// After tcaf::enableFloatingPointTraps(), a Debug build on x86-64 must STOP at the first invalid
// operation, division by zero or overflow -- and must NOT stop on underflow, which is legitimate.
// Release builds must never stop.
//
// Why the SIGFPE handler: as in test_grid_death.cpp, CTest reports a process killed by a signal
// as "Exception" (a failure) whatever the test's properties say. The handler prints a marker
// with write() (printf is not safe inside a signal handler) and exits normally; CTest's
// PASS_REGULAR_EXPRESSION then looks for the marker. The handler must exit: returning from a
// SIGFPE handler re-runs the faulting instruction, forever.

#include "tcaf/core/FloatingPointTraps.hpp"

#include <cmath>
#include <csignal>
#include <cstdio>
#include <cstdlib>
#include <string_view>
#include <unistd.h>

// Must mirror the guard in src/tcaf/core/FloatingPointTraps.cpp: traps exist only here.
#if !defined(NDEBUG) && (defined(__x86_64__) || defined(_M_X64))
#define TCAF_EXPECT_FP_TRAPS 1
#else
#define TCAF_EXPECT_FP_TRAPS 0
#endif

#if defined(__x86_64__) || defined(_M_X64)
#include <xmmintrin.h>
#endif

namespace {

    extern "C" void reportTrapAndExit(int) {
        const char msg[] = "FP TRAP: SIGFPE caught\n";
        (void)!write(STDOUT_FILENO, msg, sizeof msg - 1);
        std::_Exit(0);
    }

    // volatile: each operation then happens at run time, where a trap can see it, instead of
    // being worked out by the compiler in advance.
    volatile double zero = 0.0, one = 1.0, minusOne = -1.0, huge = 1e308, tiny = 1e-308;

    // The function must read the control register, clear three bits and write it back -- not
    // write a fixed number. From the default state (0x1f80) both look the same, so first put
    // non-default values into bits it must leave alone: rounding mode and flush-to-zero.
    int keepsOtherBits() {
#if defined(__x86_64__) || defined(_M_X64)
        _mm_setcsr(_mm_getcsr() | _MM_ROUND_TOWARD_ZERO | _MM_FLUSH_ZERO_ON);
        const unsigned int before = _mm_getcsr();
        tcaf::enableFloatingPointTraps();
        const unsigned int after = _mm_getcsr();
        const unsigned int trapMasks = _MM_MASK_INVALID | _MM_MASK_DIV_ZERO | _MM_MASK_OVERFLOW;
        const unsigned int want = TCAF_EXPECT_FP_TRAPS ? (before & ~trapMasks) : before;
        std::printf("MXCSR before %#x, after %#x, expected %#x\n", before, after, want);
        return after == want ? 0 : 1;
#else
        std::puts("not x86-64: nothing to test");
        return 77;
#endif
    }

} // namespace

int main(int argc, char** argv) {
    if (argc != 2) {
        std::fputs("usage: test_fp_traps <case>\n", stderr);
        return 2;
    }
    const std::string_view c = argv[1];
    if (c == "keeps_other_bits")
        return keepsOtherBits();

    const bool mustTrap = c == "invalid_zero_over_zero" || c == "invalid_sqrt_negative" ||
                          c == "divide_by_zero" || c == "overflow";
    if (mustTrap && !TCAF_EXPECT_FP_TRAPS) {
        std::puts("traps are off in this build (Release or not x86-64): nothing to test");
        return 77;
    }

    tcaf::enableFloatingPointTraps();
    std::signal(SIGFPE, reportTrapAndExit);

    double r = 0.0;
    if (c == "invalid_zero_over_zero")
        r = zero / zero;
    else if (c == "invalid_sqrt_negative")
        r = std::sqrt(minusOne);
    else if (c == "divide_by_zero")
        r = one / zero;
    else if (c == "overflow")
        r = huge * 10.0;
    else if (c == "underflow")
        r = tiny * 1e-10;
    else {
        std::fprintf(stderr, "unknown case '%s'\n", argv[1]);
        return 2;
    }

    // Reaching this line means nothing trapped.
    std::printf("no trap: %s gave %g\n", argv[1], r);
    return mustTrap ? 1 : 0;
}
