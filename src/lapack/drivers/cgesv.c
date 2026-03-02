/*
 * cgesv.c — Complex single-precision general linear system solve
 * Solves A*X = B using LU factorization with partial pivoting (P*A = L*U).
 * Column-major storage (LAPACK/Fortran convention).
 */
#include "../../../include/lapack_reference.h"
#include <math.h>

void cgesv_(int *n, int *nrhs, float _Complex *a, int *lda, int *ipiv,
             float _Complex *b, int *ldb, int *info)
{
    *info = 0;
    if (*n < 0)                        { *info = -1; return; }
    if (*nrhs < 0)                     { *info = -2; return; }
    if (*lda < 1 || *lda < *n)        { *info = -4; return; }
    if (*ldb < 1 || *ldb < *n)        { *info = -7; return; }
    if (*n == 0 || *nrhs == 0)         return;

    /* LU factorization with partial pivoting — column-major: a[row + col*lda] */
    for (int k = 0; k < *n; k++) {
        /* Find pivot row */
        int kpiv = k;
        float amax = cabsf(a[k + k * (*lda)]);
        for (int i = k + 1; i < *n; i++) {
            float v = cabsf(a[i + k * (*lda)]);
            if (v > amax) { amax = v; kpiv = i; }
        }
        ipiv[k] = kpiv + 1;
        if (amax == 0.0f) { *info = k + 1; return; }

        /* Swap rows */
        if (kpiv != k) {
            for (int j = 0; j < *n;    j++) {
                float _Complex t = a[k + j * (*lda)];
                a[k + j * (*lda)]    = a[kpiv + j * (*lda)];
                a[kpiv + j * (*lda)] = t;
            }
            for (int j = 0; j < *nrhs; j++) {
                float _Complex t = b[k + j * (*ldb)];
                b[k + j * (*ldb)]    = b[kpiv + j * (*ldb)];
                b[kpiv + j * (*ldb)] = t;
            }
        }

        float _Complex piv = a[k + k * (*lda)];
        for (int i = k + 1; i < *n; i++)
            a[i + k * (*lda)] /= piv;
        for (int j = k + 1; j < *n; j++) {
            float _Complex akj = a[k + j * (*lda)];
            for (int i = k + 1; i < *n; i++)
                a[i + j * (*lda)] -= a[i + k * (*lda)] * akj;
        }
    }

    /* Forward substitution: L*Y = P*B */
    for (int j = 0; j < *nrhs; j++)
        for (int i = 0; i < *n; i++) {
            float _Complex s = b[i + j * (*ldb)];
            for (int k = 0; k < i; k++) s -= a[i + k * (*lda)] * b[k + j * (*ldb)];
            b[i + j * (*ldb)] = s;
        }

    /* Backward substitution: U*X = Y */
    for (int j = 0; j < *nrhs; j++)
        for (int i = *n - 1; i >= 0; i--) {
            float _Complex s = b[i + j * (*ldb)];
            for (int k = i + 1; k < *n; k++) s -= a[i + k * (*lda)] * b[k + j * (*ldb)];
            b[i + j * (*ldb)] = s / a[i + i * (*lda)];
        }
}

void cblas_cgesv(int n, int nrhs, float _Complex *a, int lda, int *ipiv,
                 float _Complex *b, int ldb, int *info)
{
    cgesv_(&n, &nrhs, a, &lda, ipiv, b, &ldb, info);
}

/* end cgesv.c */
