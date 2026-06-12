/**
 * @file zcon2.c
 * @brief ZCON2 - Estimate reciprocal of the complex 2-norm condition number
 */

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>


#include <blas_reference.h>

static void fb_zcon2_build_gram_block(int n, const double _Complex *a, int lda, double *gram) {
    const int block_n = 2 * n;

    for (int column_i = 0; column_i < n; ++column_i) {
        for (int column_j = 0; column_j < n; ++column_j) {
            double real_part = 0.0;
            double imag_part = 0.0;

            for (int row = 0; row < n; ++row) {
                const double _Complex left = a[row + (column_i * lda)];
                const double _Complex right = a[row + (column_j * lda)];
                const double left_real = creal(left);
                const double left_imag = cimag(left);
                const double right_real = creal(right);
                const double right_imag = cimag(right);

                real_part += (left_real * right_real) + (left_imag * right_imag);
                imag_part += (left_real * right_imag) - (left_imag * right_real);
            }

            gram[(column_i * block_n) + column_j] = real_part;
            gram[(column_i * block_n) + (column_j + n)] = -imag_part;
            gram[((column_i + n) * block_n) + column_j] = imag_part;
            gram[((column_i + n) * block_n) + (column_j + n)] = real_part;
        }
    }

    for (int row = 0; row < block_n; ++row) {
        for (int column = row + 1; column < block_n; ++column) {
            const double sym_entry = 0.5 * (gram[(row * block_n) + column] + gram[(column * block_n) + row]);

            gram[(row * block_n) + column] = sym_entry;
            gram[(column * block_n) + row] = sym_entry;
        }
    }
}

static void fb_zcon2_jacobi_diagonalize(int n, double *matrix) {
    const double tolerance = 64.0 * DBL_EPSILON;
    const int max_sweeps = 64 * ((n > 1) ? n : 1);

    for (int sweep = 0; sweep < max_sweeps; ++sweep) {
        double max_offdiag = 0.0;

        for (int row = 0; row < n; ++row) {
            for (int column = row + 1; column < n; ++column) {
                const double offdiag = fabs(matrix[(row * n) + column]);

                if (offdiag > max_offdiag) {
                    max_offdiag = offdiag;
                }
            }
        }

        if (max_offdiag <= tolerance) {
            break;
        }

        for (int p = 0; p < n - 1; ++p) {
            for (int q = p + 1; q < n; ++q) {
                const double app = matrix[(p * n) + p];
                const double aqq = matrix[(q * n) + q];
                const double apq = matrix[(p * n) + q];
                const double scale = fabs(app) + fabs(aqq) + 1.0;

                if (fabs(apq) <= tolerance * scale) {
                    matrix[(p * n) + q] = 0.0;
                    matrix[(q * n) + p] = 0.0;
                    continue;
                }

                const double tau = (aqq - app) / (2.0 * apq);
                const double t = (tau == 0.0) ? 1.0 : copysign(1.0, tau) / (fabs(tau) + sqrt(1.0 + (tau * tau)));
                const double cosine = 1.0 / sqrt(1.0 + (t * t));
                const double sine = t * cosine;

                for (int k = 0; k < n; ++k) {
                    if (k == p || k == q) {
                        continue;
                    }

                    const double mkp = matrix[(k * n) + p];
                    const double mkq = matrix[(k * n) + q];
                    const double new_kp = (cosine * mkp) - (sine * mkq);
                    const double new_kq = (sine * mkp) + (cosine * mkq);

                    matrix[(k * n) + p] = new_kp;
                    matrix[(p * n) + k] = new_kp;
                    matrix[(k * n) + q] = new_kq;
                    matrix[(q * n) + k] = new_kq;
                }

                matrix[(p * n) + p] = app - (t * apq);
                matrix[(q * n) + q] = aqq + (t * apq);
                matrix[(p * n) + q] = 0.0;
                matrix[(q * n) + p] = 0.0;
            }
        }
    }
}

static double fb_zcon2_smallest_singular_value(int n, const double _Complex *a, int lda, int *info) {
    const int block_n = 2 * n;
    double *gram = NULL;
    double lambda_min = DBL_MAX;

    gram = (double *)malloc((size_t)block_n * (size_t)block_n * sizeof(double));
    if (gram == NULL) {
        *info = -6;
        return 0.0;
    }

    fb_zcon2_build_gram_block(n, a, lda, gram);
    fb_zcon2_jacobi_diagonalize(block_n, gram);

    for (int index = 0; index < block_n; ++index) {
        double eigenvalue = gram[(index * block_n) + index];

        if (eigenvalue < 0.0 && eigenvalue > -(1024.0 * DBL_EPSILON)) {
            eigenvalue = 0.0;
        }
        if (eigenvalue < lambda_min) {
            lambda_min = eigenvalue;
        }
    }

    free(gram);

    if (lambda_min <= 0.0) {
        return 0.0;
    }

    return sqrt(lambda_min);
}

LAPACK_AUX FBR_EXPORT void zcon2_(int *n, double _Complex *a, int *lda, double *anorm, double *rcond, int *info) {
    if (rcond == NULL || info == NULL || n == NULL || lda == NULL || anorm == NULL) {
        return;
    }

    *info = 0;
    *rcond = 0.0;

    if (*n < 0) {
        *info = -1;
        return;
    }
    if (*n == 0) {
        *rcond = 1.0;
        return;
    }
    if (a == NULL) {
        *info = -2;
        return;
    }
    if (*lda < *n) {
        *info = -3;
        return;
    }
    if (*anorm <= 0.0) {
        return;
    }

    const double sigma_min = fb_zcon2_smallest_singular_value(*n, a, *lda, info);
    if (*info != 0 || sigma_min <= 0.0) {
        *rcond = 0.0;
        return;
    }

    *rcond = sigma_min / (*anorm);
    if (*rcond > 1.0) {
        *rcond = 1.0;
    }
}
