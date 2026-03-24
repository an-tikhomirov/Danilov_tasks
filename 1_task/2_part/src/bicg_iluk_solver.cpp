#include "bicg_iluk_solver.hpp"

#include <cmath>
#include <iostream>
#include <vector>

static void csr_matvec(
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

static void csr_matvec_transpose(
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
            y[j] += A.a[k] * x[i];
        }
    }
}

static double dot(
    const std::vector<double>& x,
    const std::vector<double>& y)
{
    double s = 0.0;
    const int n = static_cast<int>(x.size());

    for (int i = 0; i < n; ++i)
        s += x[i] * y[i];

    return s;
}

static double norm2(const std::vector<double>& x)
{
    return std::sqrt(dot(x, x));
}

int bicg_iluk_solver(
    const CSRMatrix& A,
    const std::vector<double>& b,
    std::vector<double>& x,
    const ILUKPreconditioner& M,
    int max_iter,
    double tol)
{
    const int n = A.n;

    if (static_cast<int>(b.size()) != n)
        return -100;

    if (static_cast<int>(x.size()) != n)
        x.assign(n, 0.0);

    std::vector<double> Ax(n, 0.0);
    csr_matvec(A, x, Ax);

    std::vector<double> r(n, 0.0);
    std::vector<double> r_hat(n, 0.0);

    for (int i = 0; i < n; ++i)
    {
        r[i] = b[i] - Ax[i];
        r_hat[i] = r[i];
    }

    const double norm_b = norm2(b);
    if (norm_b == 0.0)
    {
        x.assign(n, 0.0);
        return 0;
    }

    double relres = norm2(r) / norm_b;
    if (relres < tol)
        return 0;

    std::vector<double> z(n, 0.0);
    std::vector<double> z_hat(n, 0.0);
    std::vector<double> p(n, 0.0);
    std::vector<double> p_hat(n, 0.0);
    std::vector<double> q(n, 0.0);
    std::vector<double> q_hat(n, 0.0);

    if (!apply_iluk(M, r, z))
        return -10;
    if (!apply_iluk_transpose(M, r_hat, z_hat))
        return -11;

    p = z;
    p_hat = z_hat;

    double rho_old = dot(z_hat, r);

    for (int iter = 1; iter <= max_iter; ++iter)
    {
        if (std::abs(rho_old) < 1e-30)
            return -1; // breakdown

        csr_matvec(A, p, q);
        csr_matvec_transpose(A, p_hat, q_hat);

        const double denom = dot(p_hat, q);
        if (std::abs(denom) < 1e-30)
            return -2; // breakdown

        const double alpha = rho_old / denom;

        for (int i = 0; i < n; ++i)
        {
            x[i]     += alpha * p[i];
            r[i]     -= alpha * q[i];
            r_hat[i] -= alpha * q_hat[i];
        }

        relres = norm2(r) / norm_b;
        if (relres < tol)
            return iter;

        if (!apply_iluk(M, r, z))
            return -12;
        if (!apply_iluk_transpose(M, r_hat, z_hat))
            return -13;

        const double rho_new = dot(z_hat, r);
        const double beta = rho_new / rho_old;

        for (int i = 0; i < n; ++i)
        {
            p[i]     = z[i]     + beta * p[i];
            p_hat[i] = z_hat[i] + beta * p_hat[i];
        }

        rho_old = rho_new;
    }

    return max_iter;
}