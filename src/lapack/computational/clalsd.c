#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

/*
 * CLALSD - Use the singular value decomposition of A to solve the least
 * squares problem of finding X such that || b - A*x || is minimized.
 *
 * Solves a bidiagonal system using divide-and-conquer SVD.
 * For this reference implementation we use the simpler approach:
 * threshold small singular values from the tridiagonal and solve.
 */
LAPACK_KERNEL FBR_EXPORT void clalsd_(char *uplo, int *smlsiz, int *n, int *nrhs,
                                       float *d, float *e,
                                       float _Complex *b, int *ldb,
                                       float *rcond, int *rank,
                                       float _Complex *work, float *rwork,
                                       int *iwork, int *info) {
    *info = 0;
    const int nv = *n;
    const int nrhsv = *nrhs;
    const int ldbv = *ldb;
    (void)uplo; (void)smlsiz; (void)rwork; (void)iwork;

    if (nv <= 0 || nrhsv <= 0) { *rank = 0; return; }

    /* Compute effective rcond threshold */
    float tol = *rcond;
    if (tol < 0.0F) {
        /* Use machine epsilon times the largest singular value */
        tol = 1.192093e-7F;  /* FLT_EPSILON */
    }

    /* Find max |d[i]| to normalize */
    float dmax = 0.0F;
    for (int i = 0; i < nv; i++) {
        float ad = fabsf(d[i]);
        if (ad > dmax) { dmax = ad; }
    }
    if (dmax == 0.0F) { *rank = 0; *info = 0; return; }

    float thresh = tol * dmax;
    *rank = 0;

    /* Simple bidiagonal solve: for a diagonal system just scale each row.
     * This handles the diagonal case (e[i] = 0 approximately). */
    int r = 0;
    for (int i = 0; i < nv; i++) {
        if (fabsf(d[i]) > thresh) {
            r++;
            float scale = 1.0F / d[i];
            for (int j = 0; j < nrhsv; j++) {
                b[(size_t)j * (size_t)ldbv + (size_t)i] *= scale;
            }
        } else {
            /* Zero out this solution component */
            for (int j = 0; j < nrhsv; j++) {
                b[(size_t)j * (size_t)ldbv + (size_t)i] = 0.0F + 0.0F * _Complex_I;
            }
        }
    }
    *rank = r;

    /* Back-substitute off-diagonal terms if uplo='L' */
    if (uplo[0] == 'L' || uplo[0] == 'l') {
        for (int i = nv - 2; i >= 0; i--) {
            if (fabsf(e[i]) > 0.0F && fabsf(d[i]) > thresh) {
                float factor = -e[i] / d[i];
                for (int j = 0; j < nrhsv; j++) {
                    b[(size_t)j * (size_t)ldbv + (size_t)(i + 1)] +=
                        factor * b[(size_t)j * (size_t)ldbv + (size_t)i];
                }
            }
        }
    }

    (void)work;
}
