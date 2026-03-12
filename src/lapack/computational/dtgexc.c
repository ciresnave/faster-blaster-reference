/* DTGEXC: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* dtgexc_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void dtgexc_(int * wantq, int * wantz, int * n, double * a, int * lda, double * b, int * ldb, double * q, int * ldq, double * z, int * ldz, int * ifst, int * ilst, double * work, int * lwork, int * info) {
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

/* dtgexc: C alias for Fortran-convention dtgexc_ */
FBR_EXPORT void dtgexc(int * wantq, int * wantz, int * n, double * a, int * lda, double * b, int * ldb, double * q, int * ldq, double * z, int * ldz, int * ifst, int * ilst, double * work, int * lwork, int * info) {
    dtgexc_(wantq, wantz, n, a, lda, b, ldb, q, ldq, z, ldz, ifst, ilst, work, lwork, info);
}
