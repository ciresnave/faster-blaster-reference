/* CTGSYL: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* ctgsyl_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void ctgsyl_(char * trans, int * ijob, int * m, int * n, const float _Complex * a, int * lda, const float _Complex * b, int * ldb, float _Complex * c, int * ldc, const float _Complex * d, int * ldd, const float _Complex * e, int * lde, float _Complex * f, int * ldf, float * scale, float * dif, float _Complex * work, int * lwork, int * iwork, int * info) {
    (void)trans;
    (void)ijob;
    (void)m;
    (void)n;
    (void)a;
    (void)lda;
    (void)b;
    (void)ldb;
    (void)c;
    (void)ldc;
    (void)d;
    (void)ldd;
    (void)e;
    (void)lde;
    (void)f;
    (void)ldf;
    (void)scale;
    (void)dif;
    (void)work;
    (void)lwork;
    (void)iwork;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* ctgsyl: C alias for Fortran-convention ctgsyl_ */
FBR_EXPORT void ctgsyl(char * trans, int * ijob, int * m, int * n, const float _Complex * a, int * lda, const float _Complex * b, int * ldb, float _Complex * c, int * ldc, const float _Complex * d, int * ldd, const float _Complex * e, int * lde, float _Complex * f, int * ldf, float * scale, float * dif, float _Complex * work, int * lwork, int * iwork, int * info) {
    ctgsyl_(trans, ijob, m, n, a, lda, b, ldb, c, ldc, d, ldd, e, lde, f, ldf, scale, dif, work, lwork, iwork, info);
}
