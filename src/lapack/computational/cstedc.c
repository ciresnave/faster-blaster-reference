/* CSTEDC: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* cstedc_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void cstedc_(char * compz, int * n, float * d, float * e, float _Complex * z, int * ldz, float _Complex * work, int * lwork, float * rwork, int * lrwork, int * iwork, int * liwork, int * info) {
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

/* cstedc: C alias for Fortran-convention cstedc_ */
FBR_EXPORT void cstedc(char * compz, int * n, float * d, float * e, float _Complex * z, int * ldz, float _Complex * work, int * lwork, float * rwork, int * lrwork, int * iwork, int * liwork, int * info) {
    cstedc_(compz, n, d, e, z, ldz, work, lwork, rwork, lrwork, iwork, liwork, info);
}
