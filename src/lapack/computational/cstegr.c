/* CSTEGR: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* cstegr_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void cstegr_(char * jobz, char * range, int * n, float * d, float * e, float * vl, float * vu, int * il, int * iu, float * abstol, int * m, float * w, float _Complex * z, int * ldz, int * isuppz, float * work, int * lwork, int * iwork, int * liwork, int * info) {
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

/* cstegr: C alias for Fortran-convention cstegr_ */
FBR_EXPORT void cstegr(char * jobz, char * range, int * n, float * d, float * e, float * vl, float * vu, int * il, int * iu, float * abstol, int * m, float * w, float _Complex * z, int * ldz, int * isuppz, float * work, int * lwork, int * iwork, int * liwork, int * info) {
    cstegr_(jobz, range, n, d, e, vl, vu, il, iu, abstol, m, w, z, ldz, isuppz, work, lwork, iwork, liwork, info);
}
