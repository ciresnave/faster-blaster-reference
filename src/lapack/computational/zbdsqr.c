/* ZBDSQR: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zbdsqr_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zbdsqr_(char * uplo, int * n, int * ncvt, int * nru, int * ncc, double * d, double * e, double _Complex * vt, int * ldvt, double _Complex * u, int * ldu, double _Complex * c, int * ldc, double * rwork, int * info) {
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

/* zbdsqr: C alias for Fortran-convention zbdsqr_ */
FBR_EXPORT void zbdsqr(char * uplo, int * n, int * ncvt, int * nru, int * ncc, double * d, double * e, double _Complex * vt, int * ldvt, double _Complex * u, int * ldu, double _Complex * c, int * ldc, double * rwork, int * info) {
    zbdsqr_(uplo, n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, ldc, rwork, info);
}
