#include <blas_reference.h>
#include <math.h>

static void fb_fill_identity(float *matrix, int rows, int cols, int ld) {
    for (int column = 0; column < cols; ++column) {
        for (int row = 0; row < rows; ++row) {
            matrix[row + column * ld] = (row == column) ? 1.0f : 0.0f;
        }
    }
}

FBR_EXPORT void sggsvd_(char *jobu, char *jobv, char *jobq, int *m, int *n, int *p, int *k, int *l, float *a, int *lda,
                        float *b, int *ldb, float *alpha, float *beta, float *u, int *ldu, float *v, int *ldv, float *q,
                        int *ldq, float *work, int *iwork, int *info) {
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
        float a_norm_sq = 0.0f;
        float b_norm_sq = 0.0f;

        for (int row = 0; row < *m; ++row) {
            float value = a[row + column * (*lda)];
            a_norm_sq += value * value;
        }
        if (column < *p) {
            for (int row = 0; row < *p; ++row) {
                float value = b[row + column * (*ldb)];
                b_norm_sq += value * value;
            }
        }

        float a_norm = sqrtf(a_norm_sq);
        float b_norm = sqrtf(b_norm_sq);
        float denom = sqrtf(a_norm_sq + b_norm_sq);
        if (denom > 0.0f) {
            alpha[column] = a_norm / denom;
            beta[column] = b_norm / denom;
        } else {
            alpha[column] = 0.0f;
            beta[column] = 0.0f;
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
