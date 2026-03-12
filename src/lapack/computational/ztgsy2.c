/* ZTGSY2: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* ztgsy2_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void ztgsy2_(char * trans, int * ijob, int * m, int * n, const double _Complex * a, int * lda, const double _Complex * b, int * ldb, double _Complex * c, int * ldc, const double _Complex * d, int * ldd, const double _Complex * e, int * lde, double _Complex * f, int * ldf, double * scale, double * rdsum, double * rdscal, int * info) {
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
    (void)rdsum;
    (void)rdscal;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* ztgsy2: C alias for Fortran-convention ztgsy2_ */
FBR_EXPORT void ztgsy2(char * trans, int * ijob, int * m, int * n, const double _Complex * a, int * lda, const double _Complex * b, int * ldb, double _Complex * c, int * ldc, const double _Complex * d, int * ldd, const double _Complex * e, int * lde, double _Complex * f, int * ldf, double * scale, double * rdsum, double * rdscal, int * info) {
    ztgsy2_(trans, ijob, m, n, a, lda, b, ldb, c, ldc, d, ldd, e, lde, f, ldf, scale, rdsum, rdscal, info);
}
