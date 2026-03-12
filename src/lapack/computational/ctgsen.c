/* CTGSEN: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* ctgsen_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void ctgsen_(int * ijob, int * wantq, int * wantz, int * select, int * n, float _Complex * a, int * lda, float _Complex * b, int * ldb, float _Complex * alpha, float _Complex * beta, float _Complex * q, int * ldq, float _Complex * z, int * ldz, int * m, float * pl, float * pr, float * dif, float _Complex * work, int * lwork, int * iwork, int * liwork, int * info) {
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

/* ctgsen: C alias for Fortran-convention ctgsen_ */
FBR_EXPORT void ctgsen(int * ijob, int * wantq, int * wantz, int * select, int * n, float _Complex * a, int * lda, float _Complex * b, int * ldb, float _Complex * alpha, float _Complex * beta, float _Complex * q, int * ldq, float _Complex * z, int * ldz, int * m, float * pl, float * pr, float * dif, float _Complex * work, int * lwork, int * iwork, int * liwork, int * info) {
    ctgsen_(ijob, wantq, wantz, select, n, a, lda, b, ldb, alpha, beta, q, ldq, z, ldz, m, pl, pr, dif, work, lwork, iwork, liwork, info);
}
