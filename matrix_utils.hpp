#ifndef MATRIX_UTILS_HPP
#define MATRIX_UTILS_HPP

double* create_matrix(int n);
double* create_vector(int n);

double* copy_matrix(const double* A, int n);
double* copy_vector(const double* b, int n);

void delete_matrix(double* A);
void delete_vector(double* b);

void generate_random_system(double* A, double* b, int n);
void generate_hilbert_matrix(double* H, int n);
void multiply_matrix_vector(const double* A, const double* x, double* result, int n);

double residual_norm(const double* A, const double* x, const double* b, int n);
double relative_error(const double* x, const double* x_true, int n);

#endif
