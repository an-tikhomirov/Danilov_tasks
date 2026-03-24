#ifndef BICG_ILUK_SOLVER_HPP
#define BICG_ILUK_SOLVER_HPP

#include "read_csr.hpp"
#include "iluk_preconditioner.hpp"
#include <vector>

int bicg_iluk_solver(
    const CSRMatrix& A,
    const std::vector<double>& b,
    std::vector<double>& x,
    const ILUKPreconditioner& M,
    int max_iter,
    double tol
);

#endif