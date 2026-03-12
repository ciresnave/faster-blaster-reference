/* SBDSDC: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* sbdsdc_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void sbdsdc_(char * uplo, char * compq, int * n, float * d, float * e, float * u, int * ldu, float * vt, int * ldvt, float * q, int * iq, float * work, int * iwork, int * info) {
    (void)uplo;
    (void)compq;
    (void)n;
    (void)d;
    (void)e;
    (void)u;
    (void)ldu;
    (void)vt;
    (void)ldvt;
    (void)q;
    (void)iq;
    (void)work;
    (void)iwork;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* sbdsdc: C alias for Fortran-convention sbdsdc_ */
FBR_EXPORT void sbdsdc(char * uplo, char * compq, int * n, float * d, float * e, float * u, int * ldu, float * vt, int * ldvt, float * q, int * iq, float * work, int * iwork, int * info) {
    sbdsdc_(uplo, compq, n, d, e, u, ldu, vt, ldvt, q, iq, work, iwork, info);
}
