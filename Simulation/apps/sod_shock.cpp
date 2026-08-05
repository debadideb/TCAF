// Subphase 0.1 driver -- Sod shock tube.
//
// CHECKPOINT 1 STUB. This exists only so the build system can be verified
// before any physics is written: it proves the compiler, the C++26 standard,
// the warning flags, the sanitizers and both presets all work.
//
// Replace main() once Grid / EOS / RiemannSolver / TimeIntegrator are in place.

#include <cstdio>

int main() {
    std::printf("tcaf sod_shock -- Checkpoint 1 stub (no physics yet)\n");

#if defined(__clang__)
    std::printf("  compiler    : clang %d.%d.%d\n",
                __clang_major__, __clang_minor__, __clang_patchlevel__);
#elif defined(__GNUC__)
    std::printf("  compiler    : gcc %d.%d.%d\n",
                __GNUC__, __GNUC_MINOR__, __GNUC_PATCHLEVEL__);
#endif

    std::printf("  __cplusplus : %ld\n", __cplusplus);

#ifdef __SANITIZE_ADDRESS__
    std::printf("  sanitizers  : ASan active\n");
#elif defined(__has_feature)
#  if __has_feature(address_sanitizer)
    std::printf("  sanitizers  : ASan active\n");
#  else
    std::printf("  sanitizers  : off\n");
#  endif
#else
    std::printf("  sanitizers  : off\n");
#endif

    return 0;
}
