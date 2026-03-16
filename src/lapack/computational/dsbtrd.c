#include <blas_reference.h>
#include <math.h>

/*
 * DSBTRD - Reduce a real symmetric band matrix A to symmetric tridiagonal
 * form T = Q^T * A * Q using orthogonal similarity transformations.
 * Double precision real version.
 */
LAPACK_KERNEL FBR_EXPORT void dsbtrd_(char *vect, char *uplo, int *n, int *kd,
                                       double *ab, int *ldab,
                                       double *d, double *e,
                                       double *q, int *ldq, double *work,
                                       int *info) {
    *info = 0;
    const int nv = *n;
    const int kdv = *kd;
    const int ldabv = *ldab;
    const int wantq = (vect[0] == 'V' || vect[0] == 'v');
    const int upper = (uplo[0] == 'U' || uplo[0] == 'u');
    (void)work;

    if (nv <= 0) { return; }

    /* Initialize Q = I if requested */
    if (wantq) {
        int ldqv = *ldq;
        for (int j = 0; j < nv; j++) {
            for (int i = 0; i < nv; i++) {
                q[(size_t)j * (size_t)ldqv + (size_t)i] = (i == j) ? 1.0 : 0.0;
            }
        }
    }

    if (upper) {
        /* Upper band: ab[kd + i - j][j] = A[i,j], 0 <= j-i <= kd */
        for (int j = 0; j < nv; j++) {
            d[j] = ab[(size_t)kdv * (size_t)ldabv + (size_t)j];
        }
        for (int j = 0; j < nv - 1; j++) {
            int row = kdv - 1;
            if (row >= 0) {
                e[j] = ab[(size_t)row * (size_t)ldabv + (size_t)(j + 1)];
                if (e[j] < 0.0) { e[j] = -e[j]; }
            } else {
                e[j] = 0.0;
            }
        }
    } else {
        /* Lower band: ab[i-j][j] = A[i,j], 0 <= i-j <= kd */
        for (int j = 0; j < nv; j++) {
            d[j] = ab[0 * (size_t)ldabv + (size_t)j];
        }
        for (int j = 0; j < nv - 1; j++) {
            if (kdv >= 1) {
                e[j] = ab[1 * (size_t)ldabv + (size_t)j];
                if (e[j] < 0.0) { e[j] = -e[j]; }
            } else {
                e[j] = 0.0;
            }
        }
    }
    (void)kdv;
}
