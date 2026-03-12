/* CTGSY2: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* ctgsy2_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void ctgsy2_(char * trans, int * ijob, int * m, int * n, const float _Complex * a, int * lda, const float _Complex * b, int * ldb, float _Complex * c, int * ldc, const float _Complex * d, int * ldd, const float _Complex * e, int * lde, float _Complex * f, int * ldf, float * scale, float * rdsum, float * rdscal, int * info) {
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

/* ctgsy2: C alias for Fortran-convention ctgsy2_ */
FBR_EXPORT void ctgsy2(char * trans, int * ijob, int * m, int * n, const float _Complex * a, int * lda, const float _Complex * b, int * ldb, float _Complex * c, int * ldc, const float _Complex * d, int * ldd, const float _Complex * e, int * lde, float _Complex * f, int * ldf, float * scale, float * rdsum, float * rdscal, int * info) {
    ctgsy2_(trans, ijob, m, n, a, lda, b, ldb, c, ldc, d, ldd, e, lde, f, ldf, scale, rdsum, rdscal, info);
}
