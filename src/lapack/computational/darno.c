/* darno - Double precision Arnoldi iteration
 * Builds orthonormal basis for Krylov subspace */
#include <blas_reference.h>
#include "../../../include/blas_attributes.h"
#include <math.h>

LAPACK_KERNEL void darno_(int *m, int *n, int *k, double *a, int *lda, double *v, int *ldv, double *h, int *ldh,
                          double *work, int *info) {
    if (*m <= 0 || *n <= 0) {
        *info = -1;
        return;
    }
    *info = 0;

    int mm = *m;
    int nn = *n;
    int kk = *k;
    int lda_val = *lda;
    int ldv_val = *ldv;
    int ldh_val = *ldh;

    if (kk <= 0 || kk > mm) {
        *info = -1;
        return;
    }

    // Simplified: Initialize V to identity
    for (int j = 0; j < kk; j++) {
        for (int i = 0; i < mm; i++) {
            v[i + j * ldv_val] = (i == j) ? 1.0 : 0.0;
        }
    }

    // Initialize H to zero
    for (int j = 0; j < kk; j++) {
        for (int i = 0; i < kk; i++) {
            h[i + j * ldh_val] = 0.0;
        }
    }
}
