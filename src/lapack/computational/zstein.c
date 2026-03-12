/* ZSTEIN: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zstein_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zstein_(int * n, const double * d, const double * e, int * m, const double * w, const int * iblock, const int * isplit, double _Complex * z, int * ldz, double * work, int * iwork, int * ifail, int * info) {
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

/* zstein: C alias for Fortran-convention zstein_ */
FBR_EXPORT void zstein(int * n, const double * d, const double * e, int * m, const double * w, const int * iblock, const int * isplit, double _Complex * z, int * ldz, double * work, int * iwork, int * ifail, int * info) {
    zstein_(n, d, e, m, w, iblock, isplit, z, ldz, work, iwork, ifail, info);
}
