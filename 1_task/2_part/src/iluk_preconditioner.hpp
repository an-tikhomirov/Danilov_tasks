#ifndef ILUK_PRECONDITIONER_HPP
#define ILUK_PRECONDITIONER_HPP

#include "read_csr.hpp"
#include <vector>

struct ILUKPreconditioner
{
    int n = 0;
    int level = 0;

    std::vector<double> alu;
    std::vector<int> jlu;
    std::vector<int> ju;
    std::vector<int> levs;
};

bool build_iluk( // построение предобуславливателя ILU(k)
    const CSRMatrix& A,
    int level,
    ILUKPreconditioner& M
);

bool apply_iluk( // применение предобуславливателя M^{-1}
    const ILUKPreconditioner& M,
    const std::vector<double>& rhs,
    std::vector<double>& x
);

bool apply_iluk_transpose( // применение предобуславливателя M^{-1^T}
    const ILUKPreconditioner& M,
    const std::vector<double>& rhs,
    std::vector<double>& x
);

#endif