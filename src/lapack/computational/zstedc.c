/* ZSTEDC: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zstedc_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zstedc_(char * compz, int * n, double * d, double * e, double _Complex * z, int * ldz, double _Complex * work, int * lwork, double * rwork, int * lrwork, int * iwork, int * liwork, int * info) {
    (void)compz;
    (void)n;
    (void)d;
    (void)e;
    (void)z;
    (void)ldz;
    (void)work;
    (void)lwork;
    (void)rwork;
    (void)lrwork;
    (void)iwork;
    (void)liwork;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* zstedc: C alias for Fortran-convention zstedc_ */
FBR_EXPORT void zstedc(char * compz, int * n, double * d, double * e, double _Complex * z, int * ldz, double _Complex * work, int * lwork, double * rwork, int * lrwork, int * iwork, int * liwork, int * info) {
    zstedc_(compz, n, d, e, z, ldz, work, lwork, rwork, lrwork, iwork, liwork, info);
}
