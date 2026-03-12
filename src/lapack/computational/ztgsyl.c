/* ZTGSYL: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* ztgsyl_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void ztgsyl_(char * trans, int * ijob, int * m, int * n, const double _Complex * a, int * lda, const double _Complex * b, int * ldb, double _Complex * c, int * ldc, const double _Complex * d, int * ldd, const double _Complex * e, int * lde, double _Complex * f, int * ldf, double * scale, double * dif, double _Complex * work, int * lwork, int * iwork, int * info) {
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

/* ztgsyl: C alias for Fortran-convention ztgsyl_ */
FBR_EXPORT void ztgsyl(char * trans, int * ijob, int * m, int * n, const double _Complex * a, int * lda, const double _Complex * b, int * ldb, double _Complex * c, int * ldc, const double _Complex * d, int * ldd, const double _Complex * e, int * lde, double _Complex * f, int * ldf, double * scale, double * dif, double _Complex * work, int * lwork, int * iwork, int * info) {
    ztgsyl_(trans, ijob, m, n, a, lda, b, ldb, c, ldc, d, ldd, e, lde, f, ldf, scale, dif, work, lwork, iwork, info);
}
