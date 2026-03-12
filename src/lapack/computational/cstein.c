/* CSTEIN: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* cstein_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void cstein_(int * n, const float * d, const float * e, int * m, const float * w, const int * iblock, const int * isplit, float _Complex * z, int * ldz, float * work, int * iwork, int * ifail, int * info) {
    (void)n;
    (void)d;
    (void)e;
    (void)m;
    (void)w;
    (void)iblock;
    (void)isplit;
    (void)z;
    (void)ldz;
    (void)work;
    (void)iwork;
    (void)ifail;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* cstein: C alias for Fortran-convention cstein_ */
FBR_EXPORT void cstein(int * n, const float * d, const float * e, int * m, const float * w, const int * iblock, const int * isplit, float _Complex * z, int * ldz, float * work, int * iwork, int * ifail, int * info) {
    cstein_(n, d, e, m, w, iblock, isplit, z, ldz, work, iwork, ifail, info);
}
