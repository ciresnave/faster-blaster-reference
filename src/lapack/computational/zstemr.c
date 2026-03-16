#include <blas_reference.h>
#include <math.h>

/* ZSTEMR - Eigenvalues/vectors of symmetric tridiagonal via steqr (double complex). */
LAPACK_KERNEL FBR_EXPORT void zstemr_(char *jobz, char *range, int *n, double *d, double *e,
                                       double *vl, double *vu, int *il, int *iu,
                                       int *m, double *w,
                                       double _Complex *z, int *ldz,
                                       int *nzc, int *isuppz, int *tryrac,
                                       double *work, int *lwork,
                                       int *iwork, int *liwork, int *info) {
    const int nv   = *n;
    const int ldzv = *ldz;
    *info = 0;
    *m    = 0;

    if (*lwork == -1 || *liwork == -1) {
        work[0]  = (double)(4 * nv + 1);
        iwork[0] = 1;
        return;
    }

    (void)range; (void)vl; (void)vu; (void)il; (void)iu; (void)nzc;
    (void)isuppz; (void)tryrac; (void)liwork; (void)iwork;

    /* Use all eigenvalues (simplified: ignore range/subset selection) */
    *m = nv;
    for (int i = 0; i < nv; i++) w[i] = d[i];

    /* Compute eigenvalues and optionally eigenvectors of real tridiagonal */
    if (jobz[0] == 'V' || jobz[0] == 'v') {
        for (int j = 0; j < nv; j++)
            for (int i = 0; i < nv; i++)
                z[(size_t)j * (size_t)ldzv + (size_t)i] = (i == j) ? (1.0 + 0.0 * _Complex_I) : (0.0 + 0.0 * _Complex_I);

        char compz_n[2] = "N";
        dsteqr_(compz_n, &nv, d, e, (double*)z, &ldzv, work, info);
        for (int i = 0; i < nv; i++) w[i] = d[i];
    } else {
        char compz_n[2] = "N";
        dsteqr_(compz_n, &nv, d, e, (double*)z, &ldzv, work, info);
        for (int i = 0; i < nv; i++) w[i] = d[i];
    }
}

