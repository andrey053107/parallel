#include <vector>
double gauss_inverse_parallel(int n, const std::vector<std::vector<double>>& A,
    std::vector<std::vector<double>>& inverse, int num_threads);