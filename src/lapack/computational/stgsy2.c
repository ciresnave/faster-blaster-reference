/* STGSY2: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* stgsy2_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void stgsy2_(char * trans, int * ijob, int * m, int * n, const float * a, int * lda, const float * b, int * ldb, float * c, int * ldc, const float * d, int * ldd, const float * e, int * lde, float * f, int * ldf, float * scale, float * rdsum, float * rdscal, int * iwork, int * pq, int * info) {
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
    (void)iwork;
    (void)pq;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* stgsy2: C alias for Fortran-convention stgsy2_ */
FBR_EXPORT void stgsy2(char * trans, int * ijob, int * m, int * n, const float * a, int * lda, const float * b, int * ldb, float * c, int * ldc, const float * d, int * ldd, const float * e, int * lde, float * f, int * ldf, float * scale, float * rdsum, float * rdscal, int * iwork, int * pq, int * info) {
    stgsy2_(trans, ijob, m, n, a, lda, b, ldb, c, ldc, d, ldd, e, lde, f, ldf, scale, rdsum, rdscal, iwork, pq, info);
}
