#pragma once
#include <vector>
#include <string>

double f(int k, int n, int i, int j);
void enter_matrix(std::vector<std::vector<double>>& A, int k);
void readMatrixFromFile(std::vector<std::vector<double>>& A, const std::string& filename);
void initializeMatrix(std::vector<std::vector<double>>& A, int k, const std::string& filename = "");
void print_matrix(const std::vector<std::vector<double>>& matrix, int m);
double norm(const std::vector<std::vector<double>>& A, const std::vector<std::vector<double>>& A_inv,int num_threads);