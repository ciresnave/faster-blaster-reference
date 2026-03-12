/* CTGEXC: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* ctgexc_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void ctgexc_(int * wantq, int * wantz, int * n, float _Complex * a, int * lda, float _Complex * b, int * ldb, float _Complex * q, int * ldq, float _Complex * z, int * ldz, int * ifst, int * ilst, int * info) {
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

/* ctgexc: C alias for Fortran-convention ctgexc_ */
FBR_EXPORT void ctgexc(int * wantq, int * wantz, int * n, float _Complex * a, int * lda, float _Complex * b, int * ldb, float _Complex * q, int * ldq, float _Complex * z, int * ldz, int * ifst, int * ilst, int * info) {
    ctgexc_(wantq, wantz, n, a, lda, b, ldb, q, ldq, z, ldz, ifst, ilst, info);
}
