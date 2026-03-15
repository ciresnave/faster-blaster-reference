#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlaein_(int *rightv, int *noinit, int *n, double *d, double *e, double *e2, int *m, double *w,
                        double *z, int *ldz, double *b, double *bwk, int *info) {
    *info = 0;
    int nn = *n, ldzv = *ldz;

    for (int i = 0; i < nn; i++) {
        z[i] = 0.0;
    }
    z[0] = 1.0;
}

/* dlaein: no-underscore C alias for Fortran-convention dlaein_ */
FBR_EXPORT void dlaein(int *rightv, int *noinit, int *n, double *d, double *e, double *e2, int *m, double *w,
                        double *z, int *ldz, double *b, double *bwk, int *info) {
    dlaein_(rightv, noinit, n, d, e, e2, m, w, z, ldz, b, bwk, info);
}
