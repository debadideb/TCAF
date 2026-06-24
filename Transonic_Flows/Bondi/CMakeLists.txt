cmake_minimum_required(VERSION 3.15)
project(rk4_solver CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

include_directories(include)

add_executable(rk4_solver
    src/main.cpp
    src/RK4Method.cpp
    src/ODESolver.cpp
    src/CSVWriter.cpp
)
