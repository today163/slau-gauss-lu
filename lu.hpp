#ifndef LU_HPP
#define LU_HPP

bool lu_decompose(const double* A, double* L, double* U, int n);
bool forward_substitution(const double* L, const double* b, double* y, int n);
bool backward_substitution(const double* U, const double* y, double* x, int n);
bool lu_solve(const double* L, const double* U, const double* b, double* x, int n);

#endif
