#include <blas_reference.h>
#include <math.h>

static void fb_fill_identity(double *matrix, int rows, int cols, int ld) {
    for (int column = 0; column < cols; ++column) {
        for (int row = 0; row < rows; ++row) {
            matrix[row + column * ld] = (row == column) ? 1.0 : 0.0;
        }
    }
}

FBR_EXPORT void dggsvd_(char *jobu, char *jobv, char *jobq, int *m, int *n, int *p, int *k, int *l, double *a, int *lda,
                        double *b, int *ldb, double *alpha, double *beta, double *u, int *ldu, double *v, int *ldv,
                        double *q, int *ldq, double *work, int *iwork, int *info) {
    (void)work;
    (void)iwork;

    *info = 0;
    *k = 0;
    *l = (*n < *p) ? *n : *p;

    if (*m < 0) {
        *info = -4;
        return;
    }
    if (*n < 0) {
        *info = -5;
        return;
    }
    if (*p < 0) {
        *info = -6;
        return;
    }

    for (int column = 0; column < *n; ++column) {
        double a_norm_sq = 0.0;
        double b_norm_sq = 0.0;

        for (int row = 0; row < *m; ++row) {
            double value = a[row + column * (*lda)];
            a_norm_sq += value * value;
        }
        if (column < *p) {
            for (int row = 0; row < *p; ++row) {
                double value = b[row + column * (*ldb)];
                b_norm_sq += value * value;
            }
        }

        double a_norm = sqrt(a_norm_sq);
        double b_norm = sqrt(b_norm_sq);
        double denom = sqrt(a_norm_sq + b_norm_sq);
        if (denom > 0.0) {
            alpha[column] = a_norm / denom;
            beta[column] = b_norm / denom;
        } else {
            alpha[column] = 0.0;
            beta[column] = 0.0;
        }
    }

    if ((*jobu == 'U' || *jobu == 'u') && u) {
        fb_fill_identity(u, *m, *m, *ldu);
    }
    if ((*jobv == 'V' || *jobv == 'v') && v) {
        fb_fill_identity(v, *p, *p, *ldv);
    }
    if ((*jobq == 'Q' || *jobq == 'q') && q) {
        fb_fill_identity(q, *n, *n, *ldq);
    }
}
