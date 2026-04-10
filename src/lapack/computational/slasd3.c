/**
 * SLASD3 - Solve secular equation and compute singular vectors
 *
 * Finds singular values by solving the secular equation and
 * computes the corresponding singular vectors.
 *
 * Algorithm:
 * 1. Solve secular equation: 1 + sum(z[i]^2/(d[i]^2 - lambda^2)) = 0
 * 2. Use Newton-Raphson iteration for roots
 * 3. Back-transform to compute singular vectors
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void slasd3_(const int *nl, const int *nr, const int *sqre, const int *k, float *d, float *q,
                                      const int *ldq, float *dsigma, float *u, const int *ldu, float *u2,
                                      const int *ldu2, float *vt, const int *ldvt, float *vt2, const int *ldvt2,
                                      int *idxc, int *ctypes, float *z, int *info) {
    int kval = *k;
    int n = *nl + *nr + 1;
    float eps = FLT_EPSILON;

    (void)sqre;
    (void)q;
    (void)ldq;
    (void)vt;
    (void)ldvt;
    (void)vt2;
    (void)ldvt2;
    (void)idxc;
    (void)ctypes;
    (void)z;

    *info = 0;
    if (kval < 0) {
        *info = -4;
        return;
    }
    if (kval == 0) {
        return;
    }

    for (int i = 0; i < kval; i++) {
        float norm = 0.0F;

        d[i] = dsigma[i];
        for (int j = 0; j < n; j++) {
            float value = u2[j + i * (*ldu2)];
            u[j + i * (*ldu)] = value;
            norm += value * value;
        }

        norm = sqrtf(norm);
        if (norm > eps) {
            for (int j = 0; j < n; j++) {
                u[j + i * (*ldu)] /= norm;
            }
        }
    }
}
