cmake_minimum_required(VERSION 3.10)
project(bicg_iluk_solver LANGUAGES CXX Fortran)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(BLAS REQUIRED)

add_executable(solver
    src/main.cpp
    src/read_csr.cpp
    src/iluk_preconditioner.cpp
    src/bicg_iluk_solver.cpp
)

target_include_directories(solver PRIVATE src)

target_link_libraries(solver
    PRIVATE
    ${CMAKE_SOURCE_DIR}/SPARSKIT2/libskit.a
    gfortran
    BLAS::BLAS
)