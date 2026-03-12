/* ZTGSEN: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* ztgsen_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void ztgsen_(int * ijob, int * wantq, int * wantz, int * select, int * n, double _Complex * a, int * lda, double _Complex * b, int * ldb, double _Complex * alpha, double _Complex * beta, double _Complex * q, int * ldq, double _Complex * z, int * ldz, int * m, double * pl, double * pr, double * dif, double _Complex * work, int * lwork, int * iwork, int * liwork, int * info) {
    (void)ijob;
    (void)wantq;
    (void)wantz;
    (void)select;
    (void)n;
    (void)a;
    (void)lda;
    (void)b;
    (void)ldb;
    (void)alpha;
    (void)beta;
    (void)q;
    (void)ldq;
    (void)z;
    (void)ldz;
    (void)m;
    (void)pl;
    (void)pr;
    (void)dif;
    (void)work;
    (void)lwork;
    (void)iwork;
    (void)liwork;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* ztgsen: C alias for Fortran-convention ztgsen_ */
FBR_EXPORT void ztgsen(int * ijob, int * wantq, int * wantz, int * select, int * n, double _Complex * a, int * lda, double _Complex * b, int * ldb, double _Complex * alpha, double _Complex * beta, double _Complex * q, int * ldq, double _Complex * z, int * ldz, int * m, double * pl, double * pr, double * dif, double _Complex * work, int * lwork, int * iwork, int * liwork, int * info) {
    ztgsen_(ijob, wantq, wantz, select, n, a, lda, b, ldb, alpha, beta, q, ldq, z, ldz, m, pl, pr, dif, work, lwork, iwork, liwork, info);
}
