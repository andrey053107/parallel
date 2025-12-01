#include <iostream>
#include <vector>
#include <string>
#include <chrono>
#include "matrix.hpp"
#include "gauss_inverse.hpp"
int main(int argc, char* argv[])
{
    if (argc < 5) {
        std::cerr << "Usage: " << argv[0] << " n m k [filename]" << std::endl;
        return 1;
    }

    try {
        int n = std::stoi(argv[1]);
        int m = std::stoi(argv[2]);
        int k = std::stoi(argv[3]);
        int num_threads = std::stoi(argv[4]);

        std::vector<std::vector<double>> A(n, std::vector<double>(n));
        std::vector<std::vector<double>> inverse(n, std::vector<double>(n));

        if (k == 0 && argc >= 5) {
            initializeMatrix(A, k, argv[4]);
        }
        else {
            initializeMatrix(A, k);
        }

        std::cout << "Initial matrix:" << std::endl;
        print_matrix(A, m);
        double exec_time=gauss_inverse_parallel(n, A, inverse, num_threads);

        std::cout << "Inverse matrix:" << std::endl;
        print_matrix(inverse, m); 
        auto start = std::chrono::high_resolution_clock::now();
        double residual = norm(A, inverse, num_threads);
        auto end = std::chrono::high_resolution_clock::now();
        auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start);

        std::cout << "Residual norm: " << std::scientific << residual << std::endl;
        std::cout << "Time: " << exec_time+duration.count() << " ms" << std::endl;

    }   
    catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << std::endl;
        return 1;
    }

    return 0;
}