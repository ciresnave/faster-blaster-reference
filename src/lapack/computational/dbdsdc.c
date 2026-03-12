/* DBDSDC: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* dbdsdc_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void dbdsdc_(char * uplo, char * compq, int * n, double * d, double * e, double * u, int * ldu, double * vt, int * ldvt, double * q, int * iq, double * work, int * iwork, int * info) {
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

/* dbdsdc: C alias for Fortran-convention dbdsdc_ */
FBR_EXPORT void dbdsdc(char * uplo, char * compq, int * n, double * d, double * e, double * u, int * ldu, double * vt, int * ldvt, double * q, int * iq, double * work, int * iwork, int * info) {
    dbdsdc_(uplo, compq, n, d, e, u, ldu, vt, ldvt, q, iq, work, iwork, info);
}
