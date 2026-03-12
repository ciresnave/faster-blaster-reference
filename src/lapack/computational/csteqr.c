/* CSTEQR: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* csteqr_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void csteqr_(char * compz, int * n, float * d, float * e, float _Complex * z, int * ldz, float * work, int * info) {
    (void)compz;
    (void)n;
    (void)d;
    (void)e;
    (void)z;
    (void)ldz;
    (void)work;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* csteqr: C alias for Fortran-convention csteqr_ */
FBR_EXPORT void csteqr(char * compz, int * n, float * d, float * e, float _Complex * z, int * ldz, float * work, int * info) {
    csteqr_(compz, n, d, e, z, ldz, work, info);
}
