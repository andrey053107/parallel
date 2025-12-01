#include "gauss_inverse.hpp"
#include <vector>
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <limits>
#include <pthread.h>
#include <atomic>

struct ThreadData {
    int thread_id;
    int num_threads;
    int n;
    std::vector<std::vector<double>>* augmented;
    int row;
    double pivot;
    int actual_pivot_col;
    int start_idx;
    int end_idx;
    double local_max_val;
    int local_pivot_col;
    std::atomic<bool>* task_ready;
    std::atomic<bool>* task_completed;
    int task_type; // 0 = поиск максимума, 1 = нормировка, 2 = исключение
};

void* worker_thread(void* arg) {
    ThreadData* data = static_cast<ThreadData*>(arg);
    
    while (true) {
        while (!data->task_ready->load() && !data->task_completed->load()) {
    
        }
        
        if (data->task_completed->load()) {
            break; // завершаем поток
        }
        
        // Выполняем задачу в зависимости от типа
        switch (data->task_type) {
            case 0: // Поиск максимума
                data->local_max_val = std::abs((*data->augmented)[data->row][data->row]);
                data->local_pivot_col = data->row;
                for (int j = data->start_idx; j < data->end_idx; ++j) {
                    if (std::abs((*data->augmented)[data->row][j]) > data->local_max_val) {
                        data->local_max_val = std::abs((*data->augmented)[data->row][j]);
                        data->local_pivot_col = j;
                    }
                }
                break;
                
            case 1: // Нормировка строки
                for (int col = data->start_idx; col < data->end_idx; ++col) {
                    (*data->augmented)[data->row][col] /= data->pivot;
                }
                break;
                
            case 2: // Исключение элементов
                for (int i = data->start_idx; i < data->end_idx; ++i) {
                    if (i != data->row) {
                        double factor = (*data->augmented)[i][data->actual_pivot_col];
                        for (int col = data->row; col < 2 * data->n; ++col) {
                            (*data->augmented)[i][col] -= factor * (*data->augmented)[data->row][col];
                        }
                    }
                }
                break;
        }
        
        // Помечаем задачу как выполненную
        data->task_ready->store(false);
    }
    return nullptr;
}

double gauss_inverse_parallel(int n,
    const std::vector<std::vector<double>>& A,
    std::vector<std::vector<double>>& inverse,
    int num_threads) {
    
    const double eps = std::numeric_limits<double>::epsilon();

    if (num_threads <= 0) {
        num_threads = 4;
    }

    std::vector<std::vector<double>> augmented(n, std::vector<double>(2 * n, 0.0));

    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            augmented[i][j] = A[i][j];
        }
        augmented[i][n + i] = 1.0;
    }

    std::vector<int> col_order(n);
    for (int i = 0; i < n; ++i) col_order[i] = i;

    
    pthread_t threads[num_threads];
    ThreadData thread_data[num_threads];
    std::atomic<bool> task_ready[num_threads];
    std::atomic<bool> task_completed[num_threads];
    
    
    for (int t = 0; t < num_threads; ++t) {
        task_ready[t] = false;
        task_completed[t] = false;
        thread_data[t].thread_id = t;
        thread_data[t].num_threads = num_threads;
        thread_data[t].n = n;
        thread_data[t].augmented = &augmented;
        thread_data[t].task_ready = &task_ready[t];
        thread_data[t].task_completed = &task_completed[t];
        pthread_create(&threads[t], nullptr, worker_thread, &thread_data[t]);
    }
    auto start = std::chrono::high_resolution_clock::now();
    
    for (int row = 0; row < n; ++row) {
        int cols_per_thread = n / num_threads;
        for (int t = 0; t < num_threads; ++t) {
            thread_data[t].row = row;
            thread_data[t].start_idx = t * cols_per_thread;
            thread_data[t].end_idx = (t == num_threads - 1) ? n : (t + 1) * cols_per_thread;
            thread_data[t].task_type = 0; // поиск максимума
            task_ready[t] = true; 
        }
        
        for (int t = 0; t < num_threads; ++t) {
            while (task_ready[t].load()) {
            }
        }
        
        int pivot_col = row;
        double max_val = std::abs(augmented[row][row]);
        for (int t = 0; t < num_threads; ++t) {
            if (thread_data[t].local_max_val > max_val) {
                max_val = thread_data[t].local_max_val;
                pivot_col = thread_data[t].local_pivot_col;
            }
        }

        int actual_pivot_col = col_order[row];
        if (pivot_col != row) {
            std::swap(col_order[row], col_order[pivot_col]);
            actual_pivot_col = col_order[row];
        }

        double pivot = augmented[row][actual_pivot_col];
        if (std::abs(pivot) < eps) {
            for (int t = 0; t < num_threads; ++t) {
                task_completed[t] = true;
                task_ready[t] = true; 
            }
            for (int t = 0; t < num_threads; ++t) {
                pthread_join(threads[t], nullptr);
            }
            throw std::runtime_error("Matrix is singular or nearly singular");
        }

        
        int total_cols = 2 * n - row;
        int norm_cols_per_thread = total_cols / num_threads;
        for (int t = 0; t < num_threads; ++t) {
            thread_data[t].row = row;
            thread_data[t].pivot = pivot;
            thread_data[t].actual_pivot_col = actual_pivot_col;
            thread_data[t].start_idx = row + t * norm_cols_per_thread;
            thread_data[t].end_idx = (t == num_threads - 1) ? 2 * n : row + (t + 1) * norm_cols_per_thread;
            thread_data[t].task_type = 1; //нормировка
            task_ready[t] = true;
        }
        
        for (int t = 0; t < num_threads; ++t) {
            while (task_ready[t].load()) {
            }
        }

        int rows_per_thread = n / num_threads;
        for (int t = 0; t < num_threads; ++t) {
            thread_data[t].row = row;
            thread_data[t].actual_pivot_col = actual_pivot_col;
            thread_data[t].start_idx = t * rows_per_thread;
            thread_data[t].end_idx = (t == num_threads - 1) ? n : (t + 1) * rows_per_thread;
            thread_data[t].task_type = 2; // исключение
            task_ready[t] = true;
        }
        
        for (int t = 0; t < num_threads; ++t) {
            while (task_ready[t].load()) {
            }
        }
    }
    auto end = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
    for (int t = 0; t < num_threads; ++t) {
        task_completed[t] = true;
        task_ready[t] = true; 
    }
    for (int t = 0; t < num_threads; ++t) {
        pthread_join(threads[t], nullptr);
    }


    for (int j = 0; j < n; ++j) {
        int correct_col = col_order[j];
        for (int i = 0; i < n; ++i) {
            inverse[i][correct_col] = augmented[i][n + j];
        }
    }
    return duration.count(); 
}