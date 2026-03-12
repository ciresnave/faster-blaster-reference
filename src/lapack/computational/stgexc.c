/* STGEXC: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* stgexc_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void stgexc_(int * wantq, int * wantz, int * n, float * a, int * lda, float * b, int * ldb, float * q, int * ldq, float * z, int * ldz, int * ifst, int * ilst, float * work, int * lwork, int * info) {
    (void)wantq;
    (void)wantz;
    (void)n;
    (void)a;
    (void)lda;
    (void)b;
    (void)ldb;
    (void)q;
    (void)ldq;
    (void)z;
    (void)ldz;
    (void)ifst;
    (void)ilst;
    (void)work;
    (void)lwork;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* stgexc: C alias for Fortran-convention stgexc_ */
FBR_EXPORT void stgexc(int * wantq, int * wantz, int * n, float * a, int * lda, float * b, int * ldb, float * q, int * ldq, float * z, int * ldz, int * ifst, int * ilst, float * work, int * lwork, int * info) {
    stgexc_(wantq, wantz, n, a, lda, b, ldb, q, ldq, z, ldz, ifst, ilst, work, lwork, info);
}
