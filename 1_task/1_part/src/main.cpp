#include <Eigen/Dense>
#include <Eigen/LU>
#include <iostream>
#include <cmath>
#include <chrono>

int main()
{
    const int sizes[] = {250, 500, 1000, 2000};

    std::cout << "Порядок матрицы\tВремя инициализации\tВремя решения\tНорма невязки" << std::endl;

    for (int s = 0; s < 4; ++s)
    {
        int n = sizes[s];

        Eigen::MatrixXd A(n, n);
        Eigen::VectorXd F(n);

        for (int i = 0; i < n; ++i)
        {
            for (int j = 0; j < n; ++j)
            {
                A(i, j) = (i == j) ? 1.0 : 1.0 / std::abs(i - j);
            }
        }

        for (int k = 0; k < n; ++k)
        {
            F(k) = std::sin(k + 1.0);
        }

        auto t1 = std::chrono::high_resolution_clock::now();
        Eigen::PartialPivLU<Eigen::MatrixXd> lu(A);
        auto t2 = std::chrono::high_resolution_clock::now();

        Eigen::VectorXd x = lu.solve(F);
        auto t3 = std::chrono::high_resolution_clock::now();
        Eigen::VectorXd r = A * x - F;
        double res = r.norm();
        std::chrono::duration<double> init_time = t2 - t1;
        std::chrono::duration<double> solve_time = t3 - t2;

        std::cout << n << "\t"
                  << init_time.count() << "\t"
                  << solve_time.count() << "\t"
                  << res << std::endl;
    }
    return 0;
}