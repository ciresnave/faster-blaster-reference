/* ZTGEXC: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* ztgexc_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void ztgexc_(int * wantq, int * wantz, int * n, double _Complex * a, int * lda, double _Complex * b, int * ldb, double _Complex * q, int * ldq, double _Complex * z, int * ldz, int * ifst, int * ilst, int * info) {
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
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* ztgexc: C alias for Fortran-convention ztgexc_ */
FBR_EXPORT void ztgexc(int * wantq, int * wantz, int * n, double _Complex * a, int * lda, double _Complex * b, int * ldb, double _Complex * q, int * ldq, double _Complex * z, int * ldz, int * ifst, int * ilst, int * info) {
    ztgexc_(wantq, wantz, n, a, lda, b, ldb, q, ldq, z, ldz, ifst, ilst, info);
}
