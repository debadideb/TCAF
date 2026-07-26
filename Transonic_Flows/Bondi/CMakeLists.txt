cmake_minimum_required(VERSION 3.15)
project(transonic_flows CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

include_directories(include)

set(SOLVER_SOURCES
    src/RK4Method.cpp
    src/ODESolver.cpp
    src/CSVWriter.cpp
)

add_executable(sho_solver
    ${SOLVER_SOURCES}
    src/problems/SHO.cpp
    src/mains/sho_main.cpp
)

add_executable(bondi_solver
    ${SOLVER_SOURCES}
    src/problems/BondiFlow.cpp
    src/problems/BondiFlowArcLength.cpp
    src/mains/bondi_main.cpp
)
