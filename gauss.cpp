#include "gauss.hpp"
#include "matrix_utils.hpp"

#include <cmath>


bool gauss_no_pivot(const double* A_input, const double* b_input, double* x, int n) {
    double* A = copy_matrix(A_input, n);
    double* b = copy_vector(b_input, n);

    for (int i = 0; i < n; i++) {
        if (std::fabs(A[i * n + i]) < 1e-12) {
            delete_matrix(A);
            delete_vector(b);
            return false;
        }

        for (int j = i + 1; j < n; j++) {
            double factor = A[j * n + i] / A[i * n + i];

            for (int k = i; k < n; k++) {
                A[j * n + k] -= factor * A[i * n + k];
            }

            b[j] -= factor * b[i];
        }
    }

    for (int i = n - 1; i >= 0; i--) {
        double sum = 0.0;

        for (int j = i + 1; j < n; j++) {
            sum += A[i * n + j] * x[j];
        }

        if (std::fabs(A[i * n + i]) < 1e-12) {
            delete_matrix(A);
            delete_vector(b);
            return false;
        }

        x[i] = (b[i] - sum) / A[i * n + i];
    }

    delete_matrix(A);
    delete_vector(b);

    return true;
}


bool gauss_with_pivot(const double* A_input, const double* b_input, double* x, int n) {
    double* A = copy_matrix(A_input, n);
    double* b = copy_vector(b_input, n);

    for (int i = 0; i < n; i++) {
        int pivot = i;
        double max_value = std::fabs(A[i * n + i]);

        for (int j = i + 1; j < n; j++) {
            double value = std::fabs(A[j * n + i]);

            if (value > max_value) {
                max_value = value;
                pivot = j;
            }
        }

        if (max_value < 1e-12) {
            delete_matrix(A);
            delete_vector(b);
            return false;
        }

        if (pivot != i) {
            for (int k = 0; k < n; k++) {
                double temp = A[i * n + k];
                A[i * n + k] = A[pivot * n + k];
                A[pivot * n + k] = temp;
            }

            double temp_b = b[i];
            b[i] = b[pivot];
            b[pivot] = temp_b;
        }

        for (int j = i + 1; j < n; j++) {
            double factor = A[j * n + i] / A[i * n + i];

            for (int k = i; k < n; k++) {
                A[j * n + k] -= factor * A[i * n + k];
            }

            b[j] -= factor * b[i];
        }
    }

    for (int i = n - 1; i >= 0; i--) {
        double sum = 0.0;

        for (int j = i + 1; j < n; j++) {
            sum += A[i * n + j] * x[j];
        }

        if (std::fabs(A[i * n + i]) < 1e-12) {
            delete_matrix(A);
            delete_vector(b);
            return false;
        }

        x[i] = (b[i] - sum) / A[i * n + i];
    }

    delete_matrix(A);
    delete_vector(b);

    return true;
}
