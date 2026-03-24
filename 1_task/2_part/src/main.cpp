#include "read_csr.hpp"
#include "iluk_preconditioner.hpp"
#include "bicg_iluk_solver.hpp"

#include <cmath>
#include <chrono>
#include <iostream>
#include <vector>
#include <string>

static void csr_matvec_main(
    const CSRMatrix& A,
    const std::vector<double>& x,
    std::vector<double>& y)
{
    y.assign(A.n, 0.0);

    for (int i = 0; i < A.n; ++i)
    {
        for (int k = A.ia[i] - 1; k < A.ia[i + 1] - 1; ++k)
        {
            const int j = A.ja[k] - 1;
            y[i] += A.a[k] * x[j];
        }
    }
}

int main(int argc, char** argv)
{
    std::string filename = "1.dat";
    if (argc > 1)
        filename = argv[1];

    CSRMatrix A;
    if (!readCSR(filename, A))
        return 1;

    const int levels[3] = {0, 1, 2};

    std::cout << "n\tk\tsetup_time(s)\tsolve_time(s)\titers\tres_norm\n";

    for (int idx = 0; idx < 3; ++idx)
    {
        const int K = levels[idx];

        ILUKPreconditioner M;

        const auto t1 = std::chrono::high_resolution_clock::now();
        const bool ok = build_iluk(A, K, M);
        const auto t2 = std::chrono::high_resolution_clock::now();

        if (!ok)
        {
            std::cout << A.n << "\t" << K << "\tfailed\t-\t-\t-\n";
            continue;
        }

        std::vector<double> x(A.n, 0.0);

        const auto t3 = std::chrono::high_resolution_clock::now();
        const int iters = bicg_iluk_solver(A, A.b, x, M, 5000, 1e-8);
        const auto t4 = std::chrono::high_resolution_clock::now();

        std::vector<double> Ax(A.n, 0.0);
        csr_matvec_main(A, x, Ax);

        double res_norm = 0.0;
        for (int i = 0; i < A.n; ++i)
        {
            double ri = Ax[i] - A.b[i];
            res_norm += ri * ri;
        }
        res_norm = std::sqrt(res_norm);

        std::chrono::duration<double> setup_time = t2 - t1;
        std::chrono::duration<double> solve_time = t4 - t3;

        std::cout << A.n << "\t"
                  << K << "\t"
                  << setup_time.count() << "\t"
                  << solve_time.count() << "\t"
                  << iters << "\t"
                  << res_norm << "\n";
    }

    return 0;
}