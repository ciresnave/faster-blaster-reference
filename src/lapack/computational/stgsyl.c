/* STGSYL: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* stgsyl_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void stgsyl_(char * trans, int * ijob, int * m, int * n, const float * a, int * lda, const float * b, int * ldb, float * c, int * ldc, const float * d, int * ldd, const float * e, int * lde, float * f, int * ldf, float * scale, float * dif, float * work, int * lwork, int * iwork, int * info) {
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

/* stgsyl: C alias for Fortran-convention stgsyl_ */
FBR_EXPORT void stgsyl(char * trans, int * ijob, int * m, int * n, const float * a, int * lda, const float * b, int * ldb, float * c, int * ldc, const float * d, int * ldd, const float * e, int * lde, float * f, int * ldf, float * scale, float * dif, float * work, int * lwork, int * iwork, int * info) {
    stgsyl_(trans, ijob, m, n, a, lda, b, ldb, c, ldc, d, ldd, e, lde, f, ldf, scale, dif, work, lwork, iwork, info);
}
