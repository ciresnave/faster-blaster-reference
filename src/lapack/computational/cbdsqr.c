/* CBDSQR: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* cbdsqr_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void cbdsqr_(char * uplo, int * n, int * ncvt, int * nru, int * ncc, float * d, float * e, float _Complex * vt, int * ldvt, float _Complex * u, int * ldu, float _Complex * c, int * ldc, float * rwork, int * info) {
    (void)uplo;
    (void)n;
    (void)ncvt;
    (void)nru;
    (void)ncc;
    (void)d;
    (void)e;
    (void)vt;
    (void)ldvt;
    (void)u;
    (void)ldu;
    (void)c;
    (void)ldc;
    (void)rwork;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* cbdsqr: C alias for Fortran-convention cbdsqr_ */
FBR_EXPORT void cbdsqr(char * uplo, int * n, int * ncvt, int * nru, int * ncc, float * d, float * e, float _Complex * vt, int * ldvt, float _Complex * u, int * ldu, float _Complex * c, int * ldc, float * rwork, int * info) {
    cbdsqr_(uplo, n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, ldc, rwork, info);
}
