#include "matrix_utils.hpp"

#include <cmath>
#include <random>


double* create_matrix(int n) {
    return new double[n * n];
}


double* create_vector(int n) {
    return new double[n];
}


double* copy_matrix(const double* A, int n) {
    double* copy = create_matrix(n);

    for (int i = 0; i < n * n; i++) {
        copy[i] = A[i];
    }

    return copy;
}


double* copy_vector(const double* b, int n) {
    double* copy = create_vector(n);

    for (int i = 0; i < n; i++) {
        copy[i] = b[i];
    }

    return copy;
}


void delete_matrix(double* A) {
    delete[] A;
}


void delete_vector(double* b) {
    delete[] b;
}


void generate_random_system(double* A, double* b, int n) {
    static std::mt19937 generator(42);
    std::uniform_real_distribution<double> distribution(-1.0, 1.0);

    for (int i = 0; i < n * n; i++) {
        A[i] = distribution(generator);
    }

    for (int i = 0; i < n; i++) {
        b[i] = distribution(generator);
    }
}


void generate_hilbert_matrix(double* H, int n) {
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            H[i * n + j] = 1.0 / (i + j + 1.0);
        }
    }
}


void multiply_matrix_vector(const double* A, const double* x, double* result, int n) {
    for (int i = 0; i < n; i++) {
        result[i] = 0.0;

        for (int j = 0; j < n; j++) {
            result[i] += A[i * n + j] * x[j];
        }
    }
}


double residual_norm(const double* A, const double* x, const double* b, int n) {
    if (x == nullptr) {
        return -1.0;
    }

    double* Ax = create_vector(n);
    multiply_matrix_vector(A, x, Ax, n);

    double sum = 0.0;

    for (int i = 0; i < n; i++) {
        double diff = Ax[i] - b[i];
        sum += diff * diff;
    }

    delete_vector(Ax);

    return std::sqrt(sum);
}


double relative_error(const double* x, const double* x_true, int n) {
    if (x == nullptr) {
        return -1.0;
    }

    double numerator = 0.0;
    double denominator = 0.0;

    for (int i = 0; i < n; i++) {
        double diff = x[i] - x_true[i];
        numerator += diff * diff;
        denominator += x_true[i] * x_true[i];
    }

    return std::sqrt(numerator) / std::sqrt(denominator);
}
