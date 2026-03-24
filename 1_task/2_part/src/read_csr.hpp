#ifndef READ_CSR_HPP
#define READ_CSR_HPP

#include <string>
#include <vector>

struct CSRMatrix
{
    int n = 0;
    int nnz = 0;

    std::vector<int> ia; //с какого индекса начинается каждая строка, берем из a, посл эл-т nnz+1
    std::vector<int> ja; //номер стоблца каждого элемента
    std::vector<double> a; //все ненулевые значения

    std::vector<double> b; 
};

bool readCSR(const std::string& filename, CSRMatrix& A);

#endif