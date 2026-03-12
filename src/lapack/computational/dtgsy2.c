/* DTGSY2: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* dtgsy2_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void dtgsy2_(char * trans, int * ijob, int * m, int * n, const double * a, int * lda, const double * b, int * ldb, double * c, int * ldc, const double * d, int * ldd, const double * e, int * lde, double * f, int * ldf, double * scale, double * rdsum, double * rdscal, int * iwork, int * pq, int * info) {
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

/* dtgsy2: C alias for Fortran-convention dtgsy2_ */
FBR_EXPORT void dtgsy2(char * trans, int * ijob, int * m, int * n, const double * a, int * lda, const double * b, int * ldb, double * c, int * ldc, const double * d, int * ldd, const double * e, int * lde, double * f, int * ldf, double * scale, double * rdsum, double * rdscal, int * iwork, int * pq, int * info) {
    dtgsy2_(trans, ijob, m, n, a, lda, b, ldb, c, ldc, d, ldd, e, lde, f, ldf, scale, rdsum, rdscal, iwork, pq, info);
}
