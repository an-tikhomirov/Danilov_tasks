cmake_minimum_required(VERSION 3.10)

project(dense_solver)

set(CMAKE_CXX_STANDARD 17)

include_directories(eigen)

add_executable(solver
    src/main.cpp
)
