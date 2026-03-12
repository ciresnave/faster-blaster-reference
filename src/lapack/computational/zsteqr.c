/* ZSTEQR: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zsteqr_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zsteqr_(char * compz, int * n, double * d, double * e, double _Complex * z, int * ldz, double * work, int * info) {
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

/* zsteqr: C alias for Fortran-convention zsteqr_ */
FBR_EXPORT void zsteqr(char * compz, int * n, double * d, double * e, double _Complex * z, int * ldz, double * work, int * info) {
    zsteqr_(compz, n, d, e, z, ldz, work, info);
}
