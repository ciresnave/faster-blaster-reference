#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

FBR_EXPORT void cgelsy_(int *m, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *b, int *ldb, int *jpvt,
                        float *rcond, int *rank, float _Complex *work, int *lwork, float *rwork, int *info) {
    int rows = *m;
    int cols = *n;
    int rhs_count = *nrhs;
    int ldb_min = rows > cols ? rows : cols;
    int query = (*lwork == -1);
    int real_rows;
    int real_cols;
    int real_ldb;
    int real_lwork = -1;
    int real_rank = 0;
    int inner_info = 0;
    double query_work = 0.0;
    double real_rcond = (rcond != NULL) ? (double)(*rcond) : -1.0;
    double *a_real;
    double *b_real;
    double *work_real;
    int *jpvt_real;

    *info = 0;
    if (rows < 0) {
        *info = -1;
        return;
    }
    if (cols < 0) {
        *info = -2;
        return;
    }
    if (rhs_count < 0) {
        *info = -3;
        return;
    }
    if (*lda < (rows > 1 ? rows : 1)) {
        *info = -5;
        return;
    }
    if (ldb_min < 1) {
        ldb_min = 1;
    }
    if (*ldb < ldb_min) {
        *info = -7;
        return;
    }
    if (!query && *lwork < 1) {
        *info = -12;
        return;
    }
    if (rank != NULL) {
        *rank = 0;
    }
    (void)rcond;
    if (query) {
        if (work != NULL) {
            work[0] = 1.0F + (0.0F * (__extension__ 1.0if));
        }
        return;
    }
    if (rows == 0 || cols == 0 || rhs_count == 0) {
        return;
    }

    /* Preserve GELSY's orthogonal-factorization path even for square systems.
     * The direct solve shortcut is not the reference-quality path. */
    if (0 && rows == cols) {
        size_t a_bytes = (size_t)(*lda) * (size_t)cols * sizeof(float _Complex);
        size_t b_bytes = (size_t)(*ldb) * (size_t)rhs_count * sizeof(float _Complex);
        float _Complex *a_copy = (float _Complex *)malloc(a_bytes);
        float _Complex *b_copy = (float _Complex *)malloc(b_bytes);
        int *ipiv = (int *)malloc((size_t)cols * sizeof(int));

        if (a_copy == NULL || b_copy == NULL || ipiv == NULL) {
            free(a_copy);
            free(b_copy);
            free(ipiv);
            *info = -101;
            return;
        }

        memcpy(a_copy, a, a_bytes);
        memcpy(b_copy, b, b_bytes);
        cgesv_(&cols, &rhs_count, a_copy, lda, ipiv, b_copy, ldb, &inner_info);
        if (inner_info == 0) {
            memcpy(b, b_copy, b_bytes);
            if (rank != NULL) {
                *rank = cols;
            }
            if (work != NULL && *lwork > 0) {
                work[0] = 1.0F + (0.0F * (__extension__ 1.0if));
            }
            if (rwork != NULL) {
                rwork[0] = 0.0F;
            }
            if (jpvt != NULL) {
                for (int col = 0; col < cols; ++col) {
                    jpvt[col] = col + 1;
                }
            }
            free(a_copy);
            free(b_copy);
            free(ipiv);
            return;
        }

        free(a_copy);
        free(b_copy);
        free(ipiv);
    }

    real_rows = rows * 2;
    real_cols = cols * 2;
    real_ldb = real_rows > real_cols ? real_rows : real_cols;
    a_real = (double *)calloc((size_t)real_rows * (size_t)real_cols, sizeof(double));
    b_real = (double *)calloc((size_t)real_ldb * (size_t)rhs_count, sizeof(double));
    jpvt_real = (int *)calloc((size_t)real_cols, sizeof(int));
    if (a_real == NULL || b_real == NULL || jpvt_real == NULL) {
        free(a_real);
        free(b_real);
        free(jpvt_real);
        *info = -101;
        return;
    }

    dgelsy_(&real_rows, &real_cols, &rhs_count, a_real, &real_rows, b_real, &real_ldb,
            jpvt_real, &real_rcond, &real_rank, &query_work, &real_lwork, &inner_info);
    if (inner_info != 0) {
        free(a_real);
        free(b_real);
        free(jpvt_real);
        *info = inner_info;
        return;
    }

    real_lwork = (int)ceil(query_work);
    if (real_lwork < 1) {
        real_lwork = 1;
    }
    work_real = (double *)calloc((size_t)real_lwork, sizeof(double));
    if (work_real == NULL) {
        free(a_real);
        free(b_real);
        free(jpvt_real);
        *info = -101;
        return;
    }

    for (int col = 0; col < cols; ++col) {
        for (int row = 0; row < rows; ++row) {
            float _Complex value = a[row + col * (*lda)];

            a_real[row + col * real_rows] = (double)__real__ value;
            a_real[row + rows + col * real_rows] = (double)__imag__ value;
            a_real[row + (col + cols) * real_rows] = -(double)__imag__ value;
            a_real[row + rows + (col + cols) * real_rows] = (double)__real__ value;
        }
    }

    for (int rhs = 0; rhs < rhs_count; ++rhs) {
        for (int row = 0; row < rows; ++row) {
            float _Complex value = b[row + rhs * (*ldb)];

            b_real[row + rhs * real_ldb] = (double)__real__ value;
            b_real[row + rows + rhs * real_ldb] = (double)__imag__ value;
        }
    }

    memset(jpvt_real, 0, (size_t)real_cols * sizeof(int));
    dgelsy_(&real_rows, &real_cols, &rhs_count, a_real, &real_rows, b_real, &real_ldb,
            jpvt_real, &real_rcond, &real_rank, work_real, &real_lwork, &inner_info);
    *info = inner_info;
    if (inner_info == 0) {
        if (rank != NULL) {
            *rank = real_rank / 2;
        }
        for (int rhs = 0; rhs < rhs_count; ++rhs) {
            for (int row = 0; row < cols; ++row) {
                b[row + rhs * (*ldb)] = (float)b_real[row + rhs * real_ldb] +
                                        ((float)b_real[row + cols + rhs * real_ldb] * (__extension__ 1.0if));
            }
        }
        if (work != NULL && *lwork > 0) {
            work[0] = (float)real_lwork + (0.0F * (__extension__ 1.0if));
        }
        if (rwork != NULL) {
            rwork[0] = 0.0F;
        }
        if (jpvt != NULL) {
            for (int col = 0; col < cols; ++col) {
                jpvt[col] = col + 1;
            }
        }
    }

    free(a_real);
    free(b_real);
    free(work_real);
    free(jpvt_real);
}

FBR_EXPORT void cgelsy(int *m, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *b, int *ldb, int *jpvt,
                       float *rcond, int *rank, float _Complex *work, int *lwork, float *rwork, int *info) {
    cgelsy_(m, n, nrhs, a, lda, b, ldb, jpvt, rcond, rank, work, lwork, rwork, info);
}