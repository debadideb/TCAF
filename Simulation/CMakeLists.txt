cmake_minimum_required(VERSION 3.25)
project(tcaf_simulation CXX)

set(CMAKE_CXX_STANDARD 26)
set(CMAKE_CXX_STANDARD_REQUIRED ON)  # fail at configure time rather than
                                     # silently falling back to an older standard
set(CMAKE_CXX_EXTENSIONS OFF)        # -std=c++26, not -std=gnu++26. GNU extensions
                                     # are how compiler lock-in creeps in unnoticed;
                                     # this keeps clang and gcc interchangeable.
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)  # clangd / VS Code read compile_commands.json

# ---------------------------------------------------------------------------
# Default build type
#
# Single-config generators (Makefiles, Ninja) leave CMAKE_BUILD_TYPE empty,
# which means NO optimisation flags are passed at all -- not -O0, nothing.
# Default to Debug so sanitizers are on unless speed is deliberately requested.
# ---------------------------------------------------------------------------
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE "Debug" CACHE STRING "Build type" FORCE)
  set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS
               Debug Release RelWithDebInfo MinSizeRel)
endif()

# ---------------------------------------------------------------------------
# Shared compile settings
#
# An INTERFACE library produces no binary -- it only carries settings to
# whatever links it. Keeping warning and sanitizer policy in one target means
# every executable and test gets identical treatment automatically.
#
# All flags below are spelled identically by clang and gcc, so no branching.
# ---------------------------------------------------------------------------
add_library(tcaf_options INTERFACE)

target_compile_options(tcaf_options INTERFACE
  -Wall -Wextra -Wpedantic
  # Catches silent float/double mixing -- e.g. std::sqrtf() on a double, which
  # narrows to single precision and back, quietly costing ~9 significant digits.
  # Neither -Wall/-Wextra nor -Wfloat-conversion flags that; this does.
  -Wdouble-promotion
  # Catches silent narrowing between numeric types: a double coordinate returned
  # as a std::size_t index, or a std::size_t index squeezed into an int. Both
  # happened in Grid.hpp and compiled clean without this flag.
  # Scope differs: clang's -Wconversion includes -Wsign-conversion (signed <->
  # unsigned mixing, e.g. an int loop counter passed as a std::size_t index);
  # gcc's does not. Clang is therefore the stricter preset here.
  -Wconversion
  # -Wextra brings in -Wsign-compare, which catches the signed/unsigned index
  # mistakes that ghost-cell arithmetic is prone to.
  $<$<CONFIG:Debug>:-fsanitize=address,undefined>
  $<$<CONFIG:Debug>:-fno-omit-frame-pointer>   # readable ASan stack traces
)

target_link_options(tcaf_options INTERFACE
  # The sanitizer flag is needed at BOTH compile and link time: compiling
  # instruments the code, linking pulls in the runtime library. Omitting this
  # half produces undefined-symbol errors.
  $<$<CONFIG:Debug>:-fsanitize=address,undefined>
)

# ---------------------------------------------------------------------------
# Core library
#
# PUBLIC on the include directory: headers are part of the library's interface,
# so apps/ and tests/ inherit the search path by linking tcaf_core.
# PUBLIC on tcaf_options: consumers get the same warnings and sanitizers.
# ---------------------------------------------------------------------------
add_library(tcaf_core)

target_sources(tcaf_core PRIVATE
  src/tcaf/core/ExactRiemannSolver.cpp
  src/tcaf/core/FloatingPointTraps.cpp
  src/tcaf/core/GodunovFirstOrder.cpp
  src/tcaf/core/Grid.cpp
  src/tcaf/core/IdealGasEOS.cpp
  src/tcaf/core/PiecewiseConstant.cpp
  src/tcaf/core/VarConversion.cpp
)

target_include_directories(tcaf_core PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(tcaf_core PUBLIC tcaf_options)

# ---------------------------------------------------------------------------
# Subdirectories
# ---------------------------------------------------------------------------
enable_testing()          # must be called at top level or ctest discovers nothing
add_subdirectory(apps)
add_subdirectory(tests)
