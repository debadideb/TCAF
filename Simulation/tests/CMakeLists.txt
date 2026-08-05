# CTest executables. No framework -- a test is a plain program returning 0 or
# nonzero, registered with add_test().
#
# First real test arrives with Subphase 0.1 item 6: the standalone exact-Riemann
# check against Toro Table 4.1, which must pass BEFORE the solver is wired into
# any time loop.
#
# Pattern for each:
#   add_executable(test_exact_riemann test_exact_riemann.cpp)
#   target_link_libraries(test_exact_riemann PRIVATE tcaf_core tcaf_options)
#   add_test(NAME exact_riemann COMMAND test_exact_riemann)
#
# Nothing registered yet -- ctest correctly reports "No tests were found".
