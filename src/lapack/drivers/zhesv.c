/*
 * zhesv.c — Complex double-precision Hermitian indefinite linear system solve
 * Solves A*X = B where A is Hermitian, using partial-pivot LU as a reference
 * implementation (production code would use Bunch-Kaufman).
 * Column-major storage (LAPACK/Fortran convention).
 */
#include "../../../include/lapack_reference.h"
#include <math.h>

void zhesv_(char *uplo, int *n, int *nrhs, double _Complex *a, int *lda,
            int *ipiv, double _Complex *b, int *ldb,
            double _Complex *work, int *lwork, int *info)
{
    (void)uplo;
    *info = 0;
    if (*n < 0)                          { *info = -2; return; }
    if (*nrhs < 0)                       { *info = -3; return; }
    if (*lda < 1 || *lda < *n)          { *info = -5; return; }
    if (*ldb < 1 || *ldb < *n)          { *info = -8; return; }

    /* Workspace query */
    if (*lwork == -1) {
        if (work) work[0] = (double _Complex)1;
        return;
    }

    if (*n == 0 || *nrhs == 0) return;

    /* Partial-pivot LU factorization */
    for (int k = 0; k < *n; k++) {
        int kpiv = k;
        double amax = cabs(a[k + k * (*lda)]);
        for (int i = k + 1; i < *n; i++) {
            double v = cabs(a[i + k * (*lda)]);
            if (v > amax) { amax = v; kpiv = i; }
        }
        ipiv[k] = kpiv + 1;
        if (amax == 0.0) { *info = k + 1; return; }

        if (kpiv != k) {
            for (int j = 0; j < *n; j++) {
                double _Complex t = a[k + j * (*lda)];
                a[k + j * (*lda)]    = a[kpiv + j * (*lda)];
                a[kpiv + j * (*lda)] = t;
            }
            for (int j = 0; j < *nrhs; j++) {
                double _Complex t = b[k + j * (*ldb)];
                b[k + j * (*ldb)]    = b[kpiv + j * (*ldb)];
                b[kpiv + j * (*ldb)] = t;
            }
        }

        double _Complex piv = a[k + k * (*lda)];
        for (int i = k + 1; i < *n; i++)
            a[i + k * (*lda)] /= piv;
        for (int j = k + 1; j < *n; j++) {
            double _Complex akj = a[k + j * (*lda)];
            for (int i = k + 1; i < *n; i++)
                a[i + j * (*lda)] -= a[i + k * (*lda)] * akj;
        }
    }

    /* Forward substitution */
    for (int j = 0; j < *nrhs; j++)
        for (int i = 0; i < *n; i++) {
            double _Complex s = b[i + j * (*ldb)];
            for (int k = 0; k < i; k++) s -= a[i + k * (*lda)] * b[k + j * (*ldb)];
            b[i + j * (*ldb)] = s;
        }

    /* Backward substitution */
    for (int j = 0; j < *nrhs; j++)
        for (int i = *n - 1; i >= 0; i--) {
            double _Complex s = b[i + j * (*ldb)];
            for (int k = i + 1; k < *n; k++) s -= a[i + k * (*lda)] * b[k + j * (*ldb)];
            b[i + j * (*ldb)] = s / a[i + i * (*lda)];
        }
}

void cblas_zhesv(char uplo, int n, int nrhs, double _Complex *a, int lda,
                 int *ipiv, double _Complex *b, int ldb,
                 double _Complex *work, int lwork, int *info)
{
    zhesv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, info);
}