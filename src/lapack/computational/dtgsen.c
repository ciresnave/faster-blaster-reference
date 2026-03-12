/* DTGSEN: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* dtgsen_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void dtgsen_(int * ijob, int * wantq, int * wantz, int * select, int * n, double * a, int * lda, double * b, int * ldb, double * alphar, double * alphai, double * beta, double * q, int * ldq, double * z, int * ldz, int * m, double * pl, double * pr, double * dif, double * work, int * lwork, int * iwork, int * liwork, int * info) {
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

/* dtgsen: C alias for Fortran-convention dtgsen_ */
FBR_EXPORT void dtgsen(int * ijob, int * wantq, int * wantz, int * select, int * n, double * a, int * lda, double * b, int * ldb, double * alphar, double * alphai, double * beta, double * q, int * ldq, double * z, int * ldz, int * m, double * pl, double * pr, double * dif, double * work, int * lwork, int * iwork, int * liwork, int * info) {
    dtgsen_(ijob, wantq, wantz, select, n, a, lda, b, ldb, alphar, alphai, beta, q, ldq, z, ldz, m, pl, pr, dif, work, lwork, iwork, liwork, info);
}
