#include "experiments.hpp"
#include "matrix_utils.hpp"
#include "gauss.hpp"
#include "lu.hpp"

#include <chrono>
#include <iomanip>
#include <iostream>


double current_time_seconds() {
    using namespace std::chrono;
    return duration<double>(high_resolution_clock::now().time_since_epoch()).count();
}


void experiment_one_system() {
    std::cout << "\n=== 4.1 Сравнение времени решения одной системы ===\n\n";

    int sizes[] = {100, 200, 500, 1000};
    int count_sizes = 4;

    std::cout << std::setw(8) << "n"
              << std::setw(18) << "Gauss"
              << std::setw(18) << "Gauss pivot"
              << std::setw(18) << "LU decomp"
              << std::setw(18) << "LU solve"
              << std::setw(18) << "LU total" << "\n";

    for (int s = 0; s < count_sizes; s++) {
        int n = sizes[s];

        double* A = create_matrix(n);
        double* b = create_vector(n);

        double* x1 = create_vector(n);
        double* x2 = create_vector(n);
        double* x3 = create_vector(n);

        double* L = create_matrix(n);
        double* U = create_matrix(n);

        generate_random_system(A, b, n);

        double start = current_time_seconds();
        bool ok1 = gauss_no_pivot(A, b, x1, n);
        double time_gauss = current_time_seconds() - start;

        start = current_time_seconds();
        bool ok2 = gauss_with_pivot(A, b, x2, n);
        double time_pivot = current_time_seconds() - start;

        start = current_time_seconds();
        bool ok_lu = lu_decompose(A, L, U, n);
        double time_decomp = current_time_seconds() - start;

        start = current_time_seconds();
        bool ok3 = false;

        if (ok_lu) {
            ok3 = lu_solve(L, U, b, x3, n);
        }

        double time_solve = current_time_seconds() - start;

        double res1 = ok1 ? residual_norm(A, x1, b, n) : -1.0;
        double res2 = ok2 ? residual_norm(A, x2, b, n) : -1.0;
        double res3 = ok3 ? residual_norm(A, x3, b, n) : -1.0;

        std::cout << std::setw(8) << n
                  << std::setw(18) << time_gauss
                  << std::setw(18) << time_pivot
                  << std::setw(18) << time_decomp
                  << std::setw(18) << time_solve
                  << std::setw(18) << time_decomp + time_solve << "\n";

        std::cout << "Невязки: "
                  << "без выбора = " << res1
                  << ", с выбором = " << res2
                  << ", LU = " << res3 << "\n\n";

        delete_matrix(A);
        delete_vector(b);
        delete_vector(x1);
        delete_vector(x2);
        delete_vector(x3);
        delete_matrix(L);
        delete_matrix(U);
    }
}


void experiment_many_right_parts() {
    std::cout << "\n=== 4.2 Экономия времени при нескольких правых частях ===\n\n";

    int n = 500;
    int ks[] = {1, 10, 100};
    int count_k = 3;

    double* A = create_matrix(n);
    generate_random_system(A, create_vector(n), n);

    std::cout << std::setw(8) << "k"
              << std::setw(20) << "Gauss pivot"
              << std::setw(20) << "LU method"
              << std::setw(20) << "speedup" << "\n";

    for (int index = 0; index < count_k; index++) {
        int k_count = ks[index];

        double** right_parts = new double*[k_count];

        for (int i = 0; i < k_count; i++) {
            right_parts[i] = create_vector(n);

            double* temp_A = create_matrix(n);
            generate_random_system(temp_A, right_parts[i], n);
            delete_matrix(temp_A);
        }

        double* x = create_vector(n);

        double start = current_time_seconds();

        for (int i = 0; i < k_count; i++) {
            gauss_with_pivot(A, right_parts[i], x, n);
        }

        double time_gauss = current_time_seconds() - start;

        double* L = create_matrix(n);
        double* U = create_matrix(n);

        start = current_time_seconds();

        bool ok_lu = lu_decompose(A, L, U, n);

        if (ok_lu) {
            for (int i = 0; i < k_count; i++) {
                lu_solve(L, U, right_parts[i], x, n);
            }
        }

        double time_lu = current_time_seconds() - start;

        double speedup = time_lu > 0.0 ? time_gauss / time_lu : 0.0;

        std::cout << std::setw(8) << k_count
                  << std::setw(20) << time_gauss
                  << std::setw(20) << time_lu
                  << std::setw(20) << speedup << "\n";

        for (int i = 0; i < k_count; i++) {
            delete_vector(right_parts[i]);
        }

        delete[] right_parts;
        delete_vector(x);
        delete_matrix(L);
        delete_matrix(U);
    }

    delete_matrix(A);
}


void experiment_hilbert() {
    std::cout << "\n=== 4.3 Проверка точности на матрице Гильберта ===\n\n";

    int sizes[] = {5, 10, 15};
    int count_sizes = 3;

    std::cout << std::setw(8) << "n"
              << std::setw(22) << "err Gauss"
              << std::setw(22) << "err Pivot"
              << std::setw(22) << "err LU"
              << std::setw(22) << "res Gauss"
              << std::setw(22) << "res Pivot"
              << std::setw(22) << "res LU" << "\n";

    for (int s = 0; s < count_sizes; s++) {
        int n = sizes[s];

        double* H = create_matrix(n);
        double* x_true = create_vector(n);
        double* b = create_vector(n);

        double* x1 = create_vector(n);
        double* x2 = create_vector(n);
        double* x3 = create_vector(n);

        double* L = create_matrix(n);
        double* U = create_matrix(n);

        generate_hilbert_matrix(H, n);

        for (int i = 0; i < n; i++) {
            x_true[i] = 1.0;
        }

        multiply_matrix_vector(H, x_true, b, n);

        bool ok1 = gauss_no_pivot(H, b, x1, n);
        bool ok2 = gauss_with_pivot(H, b, x2, n);

        bool ok_lu = lu_decompose(H, L, U, n);
        bool ok3 = false;

        if (ok_lu) {
            ok3 = lu_solve(L, U, b, x3, n);
        }

        double err1 = ok1 ? relative_error(x1, x_true, n) : -1.0;
        double err2 = ok2 ? relative_error(x2, x_true, n) : -1.0;
        double err3 = ok3 ? relative_error(x3, x_true, n) : -1.0;

        double res1 = ok1 ? residual_norm(H, x1, b, n) : -1.0;
        double res2 = ok2 ? residual_norm(H, x2, b, n) : -1.0;
        double res3 = ok3 ? residual_norm(H, x3, b, n) : -1.0;

        std::cout << std::setw(8) << n
                  << std::setw(22) << err1
                  << std::setw(22) << err2
                  << std::setw(22) << err3
                  << std::setw(22) << res1
                  << std::setw(22) << res2
                  << std::setw(22) << res3 << "\n";

        delete_matrix(H);
        delete_vector(x_true);
        delete_vector(b);
        delete_vector(x1);
        delete_vector(x2);
        delete_vector(x3);
        delete_matrix(L);
        delete_matrix(U);
    }
}


void run_all_experiments() {
    std::cout << "============================================================\n";
    std::cout << "Метод Гаусса и LU-разложение\n";
    std::cout << "============================================================\n";

    experiment_one_system();
    experiment_many_right_parts();
    experiment_hilbert();

    std::cout << "\nЭксперименты завершены.\n";
}
