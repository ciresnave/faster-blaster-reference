/**
 * @file dcon2.c
 * @brief DCON2 - Estimate reciprocal of the 2-norm condition number
 */

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

#include <blas_reference.h>

static void fb_dcon2_build_gram(int n, const double *a, int lda, double *gram) {
    for (int column_i = 0; column_i < n; ++column_i) {
        for (int column_j = column_i; column_j < n; ++column_j) {
            double entry = 0.0;

            for (int row = 0; row < n; ++row) {
                entry += a[row + (column_i * lda)] * a[row + (column_j * lda)];
            }

            gram[(column_i * n) + column_j] = entry;
            gram[(column_j * n) + column_i] = entry;
        }
    }
}

static void fb_dcon2_jacobi_diagonalize(int n, double *matrix) {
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

static double fb_dcon2_smallest_singular_value(int n, const double *a, int lda, int *info) {
    double *gram = NULL;
    double lambda_min = DBL_MAX;

    gram = (double *)malloc((size_t)n * (size_t)n * sizeof(double));
    if (gram == NULL) {
        *info = -6;
        return 0.0;
    }

    fb_dcon2_build_gram(n, a, lda, gram);
    fb_dcon2_jacobi_diagonalize(n, gram);

    for (int index = 0; index < n; ++index) {
        double eigenvalue = gram[(index * n) + index];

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

LAPACK_AUX FBR_EXPORT void dcon2_(int *n, double *a, int *lda, double *anorm, double *rcond, int *info) {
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

    const double sigma_min = fb_dcon2_smallest_singular_value(*n, a, *lda, info);
    if (*info != 0 || sigma_min <= 0.0) {
        *rcond = 0.0;
        return;
    }

    *rcond = sigma_min / (*anorm);
    if (*rcond > 1.0) {
        *rcond = 1.0;
    }
}
