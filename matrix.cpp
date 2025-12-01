#include "matrix.hpp"
#include <stdio.h>
#include <math.h>
#include <fstream>
#include <stdexcept>
#include <algorithm>
#include <iostream>
#include <iomanip>
#include <pthread.h>


double f(int k, int n, int i, int j)
{
    switch (k)
    {
    case 1:
        return n - std::max(i, j) + 1;
    case 2:
        return std::max(i, j);
    case 3:
        if (i == n / 2)
            return 0;
        return std::abs(i - j);
    case 4:
        return 1.0 / (i + j + 1);
    default:
        return -1;
    }
}

void enter_matrix(std::vector<std::vector<double>>& A, int k)
{
    int n = static_cast<int>(A.size());

    for (int i = 0; i < n; ++i)
    {
        for (int j = 0; j < n; ++j)
        {
            A[i][j] = f(k, n, i, j);
        }
    }
}

void readMatrixFromFile(std::vector<std::vector<double>>& A, const std::string& filename)
{
    std::ifstream file(filename);
    if (!file.is_open()) {
        throw std::runtime_error("Cannot open file: " + filename);
    }

    int n = static_cast<int>(A.size());
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            if (!(file >> A[i][j])) {
                throw std::runtime_error("Invalid data format or insufficient data in file");
            }
        }
    }
    file.close();
}

void initializeMatrix(std::vector<std::vector<double>>& A, int k, const std::string& filename)
{
    if (k == 0 && !filename.empty()) {
        readMatrixFromFile(A, filename);
    }
    else {
        enter_matrix(A, k);
    }
}

void print_matrix(const std::vector<std::vector<double>>& matrix, int m)
{
    int rows = static_cast<int>(matrix.size());
    if (rows == 0) return;

    int cols = static_cast<int>(matrix[0].size());
    int print_rows = std::min(rows, m);
    int print_cols = std::min(cols, m);

    for (int i = 0; i < print_rows; ++i)
    {
        for (int j = 0; j < print_cols; ++j)
        {
            printf(" %10.3e", matrix[i][j]);
        }
        printf("\n");
    }

    if (print_rows < rows || print_cols < cols) {
        printf("... (showing %d of %d rows and %d of %d columns)\n",
            print_rows, rows, print_cols, cols);
    }
}
struct NormThreadData {
    int thread_id;
    int num_threads;
    int n;
    const std::vector<std::vector<double>>* A;
    const std::vector<std::vector<double>>* A_inv;
    double local_max_norm;
    int start_row;
    int end_row;
};
double norm(const std::vector<std::vector<double>>& A, const std::vector<std::vector<double>>& A_inv, int num_threads)
{
   
        // Параллельная версия
        int n = static_cast<int>(A.size());
        double global_max_norm = 0.0;  // ← ОБЪЯВЛЕНИЕ ПЕРЕМЕННОЙ

        pthread_t threads[num_threads];
        NormThreadData thread_data[num_threads];

        int rows_per_thread = n / num_threads;

        // Создаем потоки
        for (int t = 0; t < num_threads; ++t) {
            thread_data[t].thread_id = t;
            thread_data[t].num_threads = num_threads;
            thread_data[t].n = n;
            thread_data[t].A = &A;
            thread_data[t].A_inv = &A_inv;
            thread_data[t].local_max_norm = 0.0;
            thread_data[t].start_row = t * rows_per_thread;
            thread_data[t].end_row = (t == num_threads - 1) ? n : (t + 1) * rows_per_thread;

            pthread_create(&threads[t], nullptr, [](void* arg) -> void* {
                NormThreadData* data = static_cast<NormThreadData*>(arg);
                for (int i = data->start_row; i < data->end_row; ++i) {
                    double sum = 0.0;
                    for (int j = 0; j < data->n; ++j) {
                        double val = 0.0;
                        for (int k = 0; k < data->n; ++k) {
                            val += (*data->A)[i][k] * (*data->A_inv)[k][j];
                        }
                        if (i == j) val -= 1.0;
                        sum += std::fabs(val);
                    }
                    if (sum > data->local_max_norm) {
                        data->local_max_norm = sum;
                    }
                }
                return nullptr;
            }, &thread_data[t]);
        }

        // Собираем результаты
        for (int t = 0; t < num_threads; ++t) {
            pthread_join(threads[t], nullptr);
            if (thread_data[t].local_max_norm > global_max_norm) {
                global_max_norm = thread_data[t].local_max_norm;
            }
        }

        return global_max_norm;  // ← ТЕПЕРЬ ПЕРЕМЕННАЯ ОБЪЯВЛЕНА
}