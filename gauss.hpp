#ifndef GAUSS_HPP
#define GAUSS_HPP

bool gauss_no_pivot(const double* A, const double* b, double* x, int n);
bool gauss_with_pivot(const double* A, const double* b, double* x, int n);

#endif
