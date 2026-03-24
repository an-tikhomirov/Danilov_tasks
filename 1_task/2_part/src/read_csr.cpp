#include "read_csr.hpp"

#include <cmath>
#include <fstream>
#include <iostream>

bool readCSR(const std::string& filename, CSRMatrix& A)
{
    std::ifstream file(filename);
    if (!file) {
        std::cerr << "Cannot open file: " << filename << '\n';
        return false;
    }

    file >> A.n;
    if (!file || A.n <= 0) {
        std::cerr << "Invalid matrix size in: " << filename << '\n';
        return false;
    }

    A.ia.resize(A.n + 1);
    for (int i = 0; i <= A.n; ++i) {
        file >> A.ia[i];
    }
    if (!file) {
        std::cerr << "Failed to read ia array\n";
        return false;
    }

    A.nnz = A.ia[A.n] - 1;
    if (A.nnz <= 0) {
        std::cerr << "Invalid nnz value\n";
        return false;
    }

    A.ja.resize(A.nnz);
    A.a.resize(A.nnz);

    for (int i = 0; i < A.nnz; ++i) {
        file >> A.ja[i];
    }
    if (!file) {
        std::cerr << "Failed to read ja array\n";
        return false;
    }

    for (int i = 0; i < A.nnz; ++i) {
        file >> A.a[i];
    }
    if (!file) {
        std::cerr << "Failed to read a array\n";
        return false;
    }

    A.b.resize(A.n);
    for (int k = 0; k < A.n; ++k) {
        A.b[k] = std::sin(static_cast<double>(k));
    }

    return true;
}