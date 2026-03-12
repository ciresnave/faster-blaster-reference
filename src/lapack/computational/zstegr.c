/* ZSTEGR: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zstegr_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zstegr_(char * jobz, char * range, int * n, double * d, double * e, double * vl, double * vu, int * il, int * iu, double * abstol, int * m, double * w, double _Complex * z, int * ldz, int * isuppz, double * work, int * lwork, int * iwork, int * liwork, int * info) {
    (void)jobz;
    (void)range;
    (void)n;
    (void)d;
    (void)e;
    (void)vl;
    (void)vu;
    (void)il;
    (void)iu;
    (void)abstol;
    (void)m;
    (void)w;
    (void)z;
    (void)ldz;
    (void)isuppz;
    (void)work;
    (void)lwork;
    (void)iwork;
    (void)liwork;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* zstegr: C alias for Fortran-convention zstegr_ */
FBR_EXPORT void zstegr(char * jobz, char * range, int * n, double * d, double * e, double * vl, double * vu, int * il, int * iu, double * abstol, int * m, double * w, double _Complex * z, int * ldz, int * isuppz, double * work, int * lwork, int * iwork, int * liwork, int * info) {
    zstegr_(jobz, range, n, d, e, vl, vu, il, iu, abstol, m, w, z, ldz, isuppz, work, lwork, iwork, liwork, info);
}
