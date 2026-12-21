# CTest executables. No framework -- a test is a plain program returning 0 or
# nonzero, registered with add_test().
#
# Pattern for each:
#   add_executable(test_exact_riemann test_exact_riemann.cpp)
#   target_link_libraries(test_exact_riemann PRIVATE tcaf_core tcaf_options)
#   add_test(NAME exact_riemann COMMAND test_exact_riemann)
#
# Run:  ctest --preset clang        (or gcc)       all tests
#       ctest --preset clang -L grid                 only the Grid tests
#       ctest --preset clang -L fp                   only the floating-point trap tests
#       ctest --preset clang -L riemann              only the ExactRiemannSolver tests
#       ctest --preset clang -L kernel               only the 1D kernel tests (item 7)

# ---------------------------------------------------------------------------
# Floating-point traps (tooling; tcaf::enableFloatingPointTraps)
# ---------------------------------------------------------------------------

# Debug on x86-64: invalid / divide-by-zero / overflow must STOP the run; underflow must not.
# Same CTest limitation as the Grid death tests below: a process killed by a signal counts as a
# failure, so test_fp_traps.cpp catches SIGFPE, prints "FP TRAP", and exits normally.
# Release builds (traps off) report the must-trap cases as "Skipped" (exit 77).
add_executable(test_fp_traps test_fp_traps.cpp)
target_link_libraries(test_fp_traps PRIVATE tcaf_core tcaf_options)

function(fp_trap_test case regex)
  add_test(NAME fp_${case} COMMAND test_fp_traps ${case})
  set_tests_properties(fp_${case} PROPERTIES
    PASS_REGULAR_EXPRESSION "${regex}"
    SKIP_RETURN_CODE 77
    LABELS fp)
endfunction()

fp_trap_test(invalid_zero_over_zero "FP TRAP")
fp_trap_test(invalid_sqrt_negative  "FP TRAP")
fp_trap_test(divide_by_zero         "FP TRAP")
fp_trap_test(overflow               "FP TRAP")
fp_trap_test(underflow              "no trap: underflow")   # must NOT trap

# Read-modify-write: bits the function must not touch (rounding, flush-to-zero) survive.
add_test(NAME fp_keeps_other_bits COMMAND test_fp_traps keeps_other_bits)
set_tests_properties(fp_keeps_other_bits PROPERTIES SKIP_RETURN_CODE 77 LABELS fp)

# ---------------------------------------------------------------------------
# Grid (Subphase 0.1, item 4)
# ---------------------------------------------------------------------------

# Values: counts, index maps, faces/centres/widths, areas/volumes, both geometries.
add_executable(test_grid test_grid.cpp)
target_link_libraries(test_grid PRIVATE tcaf_core tcaf_options)
add_test(NAME grid_values COMMAND test_grid)
set_tests_properties(grid_values PROPERTIES LABELS grid)

# Rejections: each case makes one illegal call; the named assert must fire.
#
# Why not WILL_FAIL: CTest reports a process killed by abort() (what a failing
# assert does) as "Exception", a FAILURE, even with WILL_FAIL or
# PASS_REGULAR_EXPRESSION set (checked, CTest 4.5.1). test_grid_death.cpp turns
# the abort into a normal exit, and PASS_REGULAR_EXPRESSION checks the printed
# assert CONDITION -- so a different assert firing, or none, fails the test.
# The regex matches the condition text only (not the function name), because
# macOS and glibc print assert messages in different orders.
#
# Release builds define NDEBUG and compile asserts out: the program exits 77,
# reported as "Skipped".
add_executable(test_grid_death test_grid_death.cpp)
target_link_libraries(test_grid_death PRIVATE tcaf_core tcaf_options)

function(grid_rejects case regex)
  add_test(NAME grid_rejects_${case} COMMAND test_grid_death ${case})
  set_tests_properties(grid_rejects_${case} PROPERTIES
    PASS_REGULAR_EXPRESSION "${regex}"
    SKIP_RETURN_CODE 77
    LABELS grid)
endfunction()

# Constructor: illegal axis specifications.
grid_rejects(ctor_ax0_no_cells           "axis_0\\.nphysical > 0")
grid_rejects(ctor_ax1_no_cells           "axis_1\\.nphysical > 0")
grid_rejects(ctor_ax0_max_below_min      "axis_0\\.max > axis_0\\.min")
grid_rejects(ctor_ax1_max_equals_min     "axis_1\\.max > axis_1\\.min")
grid_rejects(ctor_cylindrical_negative_R "axis_0\\.min >= 0\\.0")

# Index maps: first index past the end, in i and in j, on a lopsided grid.
grid_rejects(cellIndex_i_past_end        "i < ax0NTotal_ &&")
grid_rejects(cellIndex_j_past_end        "j < ax1NTotal_ &&")
grid_rejects(ax0FaceIndex_i_past_end     "i < \\(ax0NTotal_ \\+ 1\\)")
grid_rejects(ax0FaceIndex_j_past_end     "j < ax1NTotal_ &&")
grid_rejects(ax1FaceIndex_i_past_end     "i < ax0NTotal_ &&")
grid_rejects(ax1FaceIndex_j_past_end     "j < \\(ax1NTotal_ \\+ 1\\)")

# ---------------------------------------------------------------------------
# ExactRiemannSolver (Subphase 0.1, items 5-6 -> Checkpoint 2)
# ---------------------------------------------------------------------------

# Values: Toro's five tests + two sonic fans vs a 60-digit reference; mirror, passive v,
# consistency, Galilean shift; the near-vacuum Newton regression.
add_executable(test_exact_riemann test_exact_riemann.cpp)
target_link_libraries(test_exact_riemann PRIVATE tcaf_core tcaf_options)
add_test(NAME riemann_values COMMAND test_exact_riemann)
set_tests_properties(riemann_values PROPERTIES LABELS riemann)

# Rejections: same SIGABRT -> PASS_REGULAR_EXPRESSION mechanism as the Grid death tests above,
# but with FP traps ON, so each assert must fire before any NaN/inf is made.
add_executable(test_exact_riemann_death test_exact_riemann_death.cpp)
target_link_libraries(test_exact_riemann_death PRIVATE tcaf_core tcaf_options)

function(riemann_rejects case regex)
  add_test(NAME riemann_rejects_${case} COMMAND test_exact_riemann_death ${case})
  set_tests_properties(riemann_rejects_${case} PROPERTIES
    PASS_REGULAR_EXPRESSION "${regex}"
    SKIP_RETURN_CODE 77
    LABELS riemann)
endfunction()

# Physically inadmissible inputs.
riemann_rejects(vacuum_generated   "\\(uR - uL\\) < \\(2 \\* \\(aL \\+ aR\\) / \\(gamma - 1\\)\\)")
riemann_rejects(rho_left_zero      "\\(rhoL > 0 && rhoR > 0\\)")
riemann_rejects(rho_right_negative "\\(rhoL > 0 && rhoR > 0\\)")
riemann_rejects(p_left_zero        "\\(pL > 0 && pR > 0\\)")
riemann_rejects(p_right_negative   "\\(pL > 0 && pR > 0\\)")

# Span sizes.
riemann_rejects(WL_wrong_size      "WL\\.size\\(\\) == NVAR")
riemann_rejects(WR_wrong_size      "WR\\.size\\(\\) == NVAR")
riemann_rejects(W_wrong_size       "W\\.size\\(\\) == NVAR")
riemann_rejects(F_wrong_size       "F\\.size\\(\\) == NVAR")

# ---------------------------------------------------------------------------
# 1D kernel: PiecewiseConstant + GodunovFirstOrder (Subphase 0.1, item 7)
# ---------------------------------------------------------------------------

# Values: self-addressing data for the reconstruction; a Sod row vs the 60-digit reference flux;
# rows where every cell differs vs direct solver calls; ghost delegation; one scheme per axis.
add_executable(test_flux_kernel test_flux_kernel.cpp)
target_link_libraries(test_flux_kernel PRIVATE tcaf_core tcaf_options)
add_test(NAME kernel_values COMMAND test_flux_kernel)
set_tests_properties(kernel_values PROPERTIES LABELS kernel)

# Rejections: same SIGABRT -> PASS_REGULAR_EXPRESSION mechanism as above, FP traps ON.
add_executable(test_flux_kernel_death test_flux_kernel_death.cpp)
target_link_libraries(test_flux_kernel_death PRIVATE tcaf_core tcaf_options)

function(kernel_rejects case regex)
  add_test(NAME kernel_rejects_${case} COMMAND test_flux_kernel_death ${case})
  set_tests_properties(kernel_rejects_${case} PROPERTIES
    PASS_REGULAR_EXPRESSION "${regex}"
    SKIP_RETURN_CODE 77
    LABELS kernel)
endfunction()

# PiecewiseConstant::computeFaceStates
kernel_rejects(pc_no_ghosts              "requiredGhosts_ <= nGhost")
kernel_rejects(pc_W_one_cell_short       "W\\.size\\(\\) == \\(\\(nPhysical \\+ 2 \\* nGhost\\) \\* NVAR\\)")
kernel_rejects(pc_widths_one_short       "mesh\\.cell_widths\\.size\\(\\) == \\(nPhysical \\+ 2 \\* nGhost\\)")
kernel_rejects(pc_WL_one_face_short      "WL\\.size\\(\\) == \\(nPhysical \\+ 1\\) \\* NVAR && WR\\.size\\(\\)")
kernel_rejects(pc_WR_one_face_short      "WL\\.size\\(\\) == \\(nPhysical \\+ 1\\) \\* NVAR && WR\\.size\\(\\)")

# GodunovFirstOrder
kernel_rejects(godunov_zero_cells        "nPhysical > 0")
kernel_rejects(godunov_wrong_axis        "mesh\\.nphysical == nPhysical_")
kernel_rejects(godunov_F_one_face_short  "F\\.size\\(\\) == \\(\\(nPhysical_ \\+ 1\\) \\* NVAR\\)")
kernel_rejects(godunov_no_ghosts         "requiredGhosts_ <= nGhost")
