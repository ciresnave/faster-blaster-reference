/* STGSEN: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* stgsen_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void stgsen_(int * ijob, int * wantq, int * wantz, int * select, int * n, float * a, int * lda, float * b, int * ldb, float * alphar, float * alphai, float * beta, float * q, int * ldq, float * z, int * ldz, int * m, float * pl, float * pr, float * dif, float * work, int * lwork, int * iwork, int * liwork, int * info) {
    (void)ijob;
    (void)wantq;
    (void)wantz;
    (void)select;
    (void)n;
    (void)a;
    (void)lda;
    (void)b;
    (void)ldb;
    (void)alphar;
    (void)alphai;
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

/* stgsen: C alias for Fortran-convention stgsen_ */
FBR_EXPORT void stgsen(int * ijob, int * wantq, int * wantz, int * select, int * n, float * a, int * lda, float * b, int * ldb, float * alphar, float * alphai, float * beta, float * q, int * ldq, float * z, int * ldz, int * m, float * pl, float * pr, float * dif, float * work, int * lwork, int * iwork, int * liwork, int * info) {
    stgsen_(ijob, wantq, wantz, select, n, a, lda, b, ldb, alphar, alphai, beta, q, ldq, z, ldz, m, pl, pr, dif, work, lwork, iwork, liwork, info);
}
