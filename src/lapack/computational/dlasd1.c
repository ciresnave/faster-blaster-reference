/**
 * DLASD1 - Merge two subproblems in divide-and-conquer SVD (double precision)
 * Same algorithm as SLASD1 but with double precision arithmetic.
 */
#include <blas_reference.h>

#include "../../../include/blas_attributes.h"
#include <string.h>

extern void dlasd2_(const int *, const int *, const int *, int *, double *, double *, double *, double *, double *,
                    const int *, double *, const int *, double *, double *, const int *, double *, const int *, int *,
                    int *, int *, int *, int *, int *);
extern void dlasd3_(int *, int *, int *, int *, double *, double *, int *, double *, double *, int *, double *, int *,
                    double *, int *, double *, int *, int *, int *, double *, int *);
extern void dlamrg_(const int *, const int *, const double *, const int *, const int *, int *);

LAPACK_KERNEL FBR_EXPORT void dlasd1_(int *nl, int *nr, int *sqre, double *d, double *alpha, double *beta, double *u, int *ldu,
                           double *vt, int *ldvt, int *idxq, int *iwork, double *work, int *info) {
    *info = 0;
    int nlval = *nl;
    int nrval = *nr;
    int n = nlval + nrval + 1;
    int m = n + *sqre;

    if (nlval < 1) {
        *info = -1;
        return;
    }
    if (nrval < 1) {
        *info = -2;
        return;
    }
    if (*sqre < 0 || *sqre > 1) {
        *info = -3;
        return;
    }
    if (n == 0)
        return;

    d[nlval] = fabs(*alpha);

    int k = 0;
    double z[256];
    memset(z, 0, sizeof(z));

    dlasd2_(&nlval, &nrval, sqre, &k, d, z, alpha, beta, u, ldu, vt, ldvt, work, &work[m], &m, &work[2 * m], &m,
            &iwork[0], &iwork[n], &iwork[2 * n], &iwork[3 * n], &iwork[4 * n], info);

    if (*info != 0 || k == 0)
        return;

    dlasd3_(&nlval, &nrval, sqre, &k, d, &work[0], &m, work, u, ldu, &work[m], &m, vt, ldvt, &work[2 * m], &m,
            &iwork[0], &iwork[n], z, info);

    if (*info != 0)
        return;

    int one = 1;
    dlamrg_(&k, &nrval, d, &one, &one, idxq);
}

/* dlasd1: no-underscore C alias for Fortran-convention dlasd1_ */
FBR_EXPORT void dlasd1(int *nl, int *nr, int *sqre, double *d, double *alpha, double *beta, double *u, int *ldu,
                           double *vt, int *ldvt, int *idxq, int *iwork, double *work, int *info) {
    dlasd1_(nl, nr, sqre, d, alpha, beta, u, ldu, vt, ldvt, idxq, iwork, work, info);
}
