#include "iluk_preconditioner.hpp"

#include <vector>

extern "C"
{
    void iluk_(
        const int* n,
        const double* a,
        const int* ja,
        const int* ia,
        const int* lfil,
        double* alu,
        int* jlu,
        int* ju,
        int* levs,
        const int* iwk,
        double* w,
        int* jw,
        int* ierr
    );

    void lusol_(
        const int* n,
        const double* y,
        double* x,
        const double* alu,
        const int* jlu,
        const int* ju
    );

    void lutsol_(
        const int* n,
        const double* y,
        double* x,
        const double* alu,
        const int* jlu,
        const int* ju
    );
}

bool build_iluk(
    const CSRMatrix& A,
    int level,
    ILUKPreconditioner& M)
{
    M.n = A.n;
    M.level = level;

    const int n = A.n;
    const int lfil = level;

    const int iwk = 50 * A.nnz + 20 * n + 1000;

    M.alu.assign(iwk + 1, 0.0);
    M.jlu.assign(iwk + 1, 0);
    M.ju.assign(n + 1, 0);
    M.levs.assign(iwk + 1, 0);

    std::vector<double> w(n + 1, 0.0);
    std::vector<int> jw(3 * n + 1, 0);

    int ierr = 0;

    iluk_(
        &n,
        A.a.data(),
        A.ja.data(),
        A.ia.data(),
        &lfil,
        M.alu.data(),
        M.jlu.data(),
        M.ju.data(),
        M.levs.data(),
        &iwk,
        w.data(),
        jw.data(),
        &ierr
    );

    if (ierr != 0)
        return false;

    return true;
}

bool apply_iluk(
    const ILUKPreconditioner& M,
    const std::vector<double>& rhs,
    std::vector<double>& x)
{
    if (static_cast<int>(rhs.size()) != M.n)
        return false;

    x.assign(M.n, 0.0);
    int n = M.n;

    lusol_(
        &n,
        rhs.data(),
        x.data(),
        M.alu.data(),
        M.jlu.data(),
        M.ju.data()
    );

    return true;
}

bool apply_iluk_transpose(
    const ILUKPreconditioner& M,
    const std::vector<double>& rhs,
    std::vector<double>& x)
{
    if (static_cast<int>(rhs.size()) != M.n)
        return false;

    x.assign(M.n, 0.0);
    int n = M.n;

    lutsol_(
        &n,
        rhs.data(),
        x.data(),
        M.alu.data(),
        M.jlu.data(),
        M.ju.data()
    );

    return true;
}