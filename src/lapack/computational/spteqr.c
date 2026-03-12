/* SPTEQR: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* spteqr_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void spteqr_(char * compz, int * n, float * d, float * e, float * z, int * ldz, float * work, int * info) {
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

/* spteqr: C alias for Fortran-convention spteqr_ */
FBR_EXPORT void spteqr(char * compz, int * n, float * d, float * e, float * z, int * ldz, float * work, int * info) {
    spteqr_(compz, n, d, e, z, ldz, work, info);
}
