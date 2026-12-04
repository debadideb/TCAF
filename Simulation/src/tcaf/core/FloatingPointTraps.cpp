#include "tcaf/core/FloatingPointTraps.hpp"

#if !defined(NDEBUG) && (defined(__x86_64__) || defined(_M_X64))
#include <xmmintrin.h>
#endif

void tcaf::enableFloatingPointTraps() {
#if !defined(NDEBUG) && (defined(__x86_64__) || defined(_M_X64))
    unsigned int settings = _mm_getcsr();
    settings &= ~(_MM_MASK_INVALID | _MM_MASK_DIV_ZERO | _MM_MASK_OVERFLOW);
    _mm_setcsr(settings);
#endif
}
