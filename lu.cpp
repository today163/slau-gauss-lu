#include "lu.hpp"

#include <cmath>


bool lu_decompose(const double* A, double* L, double* U, int n) {
    for (int i = 0; i < n * n; i++) {
        L[i] = 0.0;
        U[i] = 0.0;
    }

    for (int i = 0; i < n; i++) {
        L[i * n + i] = 1.0;
    }

    for (int i = 0; i < n; i++) {
        for (int j = i; j < n; j++) {
            double sum = 0.0;

            for (int k = 0; k < i; k++) {
                sum += L[i * n + k] * U[k * n + j];
            }

            U[i * n + j] = A[i * n + j] - sum;
        }

        if (std::fabs(U[i * n + i]) < 1e-12) {
            return false;
        }

        for (int j = i + 1; j < n; j++) {
            double sum = 0.0;

            for (int k = 0; k < i; k++) {
                sum += L[j * n + k] * U[k * n + i];
            }

            L[j * n + i] = (A[j * n + i] - sum) / U[i * n + i];
        }
    }

    return true;
}


bool forward_substitution(const double* L, const double* b, double* y, int n) {
    for (int i = 0; i < n; i++) {
        double sum = 0.0;

        for (int j = 0; j < i; j++) {
            sum += L[i * n + j] * y[j];
        }

        if (std::fabs(L[i * n + i]) < 1e-12) {
            return false;
        }

        y[i] = (b[i] - sum) / L[i * n + i];
    }

    return true;
}


bool backward_substitution(const double* U, const double* y, double* x, int n) {
    for (int i = n - 1; i >= 0; i--) {
        double sum = 0.0;

        for (int j = i + 1; j < n; j++) {
            sum += U[i * n + j] * x[j];
        }

        if (std::fabs(U[i * n + i]) < 1e-12) {
            return false;
        }

        x[i] = (y[i] - sum) / U[i * n + i];
    }

    return true;
}


bool lu_solve(const double* L, const double* U, const double* b, double* x, int n) {
    double* y = new double[n];

    bool ok_forward = forward_substitution(L, b, y, n);

    if (!ok_forward) {
        delete[] y;
        return false;
    }

    bool ok_backward = backward_substitution(U, y, x, n);

    delete[] y;

    return ok_backward;
}
