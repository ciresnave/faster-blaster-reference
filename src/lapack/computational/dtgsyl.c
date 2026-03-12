/* DTGSYL: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* dtgsyl_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void dtgsyl_(char * trans, int * ijob, int * m, int * n, const double * a, int * lda, const double * b, int * ldb, double * c, int * ldc, const double * d, int * ldd, const double * e, int * lde, double * f, int * ldf, double * scale, double * dif, double * work, int * lwork, int * iwork, int * info) {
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

/* dtgsyl: C alias for Fortran-convention dtgsyl_ */
FBR_EXPORT void dtgsyl(char * trans, int * ijob, int * m, int * n, const double * a, int * lda, const double * b, int * ldb, double * c, int * ldc, const double * d, int * ldd, const double * e, int * lde, double * f, int * ldf, double * scale, double * dif, double * work, int * lwork, int * iwork, int * info) {
    dtgsyl_(trans, ijob, m, n, a, lda, b, ldb, c, ldc, d, ldd, e, lde, f, ldf, scale, dif, work, lwork, iwork, info);
}
