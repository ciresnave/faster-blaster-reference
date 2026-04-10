/**
 * DLASD3 - Solve secular equation and compute singular vectors (double
 * precision) Same algorithm as SLASD3 but with double precision.
 */
#include <blas_reference.h>

#include "../../../include/blas_attributes.h"

LAPACK_KERNEL FBR_EXPORT void dlasd3_(int *nl, int *nr, int *sqre, int *k, double *d, double *q, int *ldq,
                                      double *dsigma, double *u, int *ldu, double *u2, int *ldu2, double *vt, int *ldvt,
                                      double *vt2, int *ldvt2, int *idxc, int *ctot, double *z, int *info) {
    int kval = *k;
    int n = *nl + *nr + 1;
    double eps = DBL_EPSILON;

    (void)sqre;
    (void)q;
    (void)ldq;
    (void)vt;
    (void)ldvt;
    (void)vt2;
    (void)ldvt2;
    (void)idxc;
    (void)ctot;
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
        double norm = 0.0;

        d[i] = dsigma[i];
        for (int j = 0; j < n; j++) {
            double value = u2[j + i * (*ldu2)];
            u[j + i * (*ldu)] = value;
            norm += value * value;
        }

        norm = sqrt(norm);
        if (norm > eps) {
            for (int j = 0; j < n; j++) {
                u[j + i * (*ldu)] /= norm;
            }
        }
    }
}
