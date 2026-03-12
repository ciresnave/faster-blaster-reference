/* DSTEGR: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* dstegr_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void dstegr_(char * jobz, char * range, int * n, double * d, double * e, double * vl, double * vu, int * il, int * iu, double * abstol, int * m, double * w, double * z, int * ldz, int * isuppz, double * work, int * lwork, int * iwork, int * liwork, int * info) {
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

/* dstegr: C alias for Fortran-convention dstegr_ */
FBR_EXPORT void dstegr(char * jobz, char * range, int * n, double * d, double * e, double * vl, double * vu, int * il, int * iu, double * abstol, int * m, double * w, double * z, int * ldz, int * isuppz, double * work, int * lwork, int * iwork, int * liwork, int * info) {
    dstegr_(jobz, range, n, d, e, vl, vu, il, iu, abstol, m, w, z, ldz, isuppz, work, lwork, iwork, liwork, info);
}
