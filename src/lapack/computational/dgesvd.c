/* dgesvd_ - Double-precision SVD using dgebrd_ + dbdsqr_ */
#include <blas_reference.h>
#include <string.h>

extern void dgebrd_(const int *m, const int *n, double *a, const int *lda, double *d, double *e, double *tauq,
                    double *taup, double *work, const int *lwork, int *info);

extern void dbdsqr_(const char *uplo, const int *n, const int *ncvt, const int *nru, const int *ncc, double *d,
                    double *e, double *vt, const int *ldvt, double *u, const int *ldu, double *c, const int *ldc,
                    double *work, int *info);

LAPACK_KERNEL FBR_EXPORT void dgesvd_(char *jobu, char *jobvt, int *m, int *n, double *a, int *lda, double *s, double *u, int *ldu,
                           double *vt, int *ldvt, double *work, int *lwork, int *info) {
    int mm = *m, nn = *n;
    int minmn = (mm < nn) ? mm : nn;
    int zero = 0, lwork_brd, info_brd = 0;
    double dummy_e[1024], tauq[1024], taup[1024], work_brd[4096];
    double *e_arr, *tq, *tp;
    char uplo = (mm >= nn) ? 'U' : 'L';
    (void)jobu;
    (void)jobvt;
    (void)u;
    (void)ldu;
    (void)vt;
    (void)ldvt;

    *info = 0;
    if (mm < 0 || nn < 0 || minmn > 1024) {
        *info = -99;
        return;
    }

    /* Step 1: reduce A to bidiagonal form */
    lwork_brd = *lwork > 0 ? *lwork : 4096;
    if (lwork_brd > 4096)
        lwork_brd = 4096;
    e_arr = dummy_e;
    tq = tauq;
    tp = taup;

    dgebrd_(m, n, a, lda, s, e_arr, tq, tp, work_brd, &lwork_brd, &info_brd);
    if (info_brd != 0) {
        *info = info_brd;
        return;
    }

    /* Step 2: compute singular values from bidiagonal matrix */
    {
        int nn2 = minmn;
        int one = 1;
        double bdsqr_work[4096];
        double dummy_mat[1] = {0.0};
        dbdsqr_(&uplo, &nn2, &zero, &zero, &zero, s, e_arr, dummy_mat, &one, dummy_mat, &one, dummy_mat, &one,
                bdsqr_work, info);
    }

    /* Sort singular values in descending order (LAPACK convention) */
    if (*info == 0) {
        int i, j;
        for (i = 0; i < minmn - 1; i++) {
            for (j = i + 1; j < minmn; j++) {
                if (s[j] > s[i]) {
                    double tmp = s[i];
                    s[i] = s[j];
                    s[j] = tmp;
                }
            }
        }
    }
}

/* dgesvd: no-underscore C alias for Fortran-convention dgesvd_ */
FBR_EXPORT void dgesvd(char *jobu, char *jobvt, int *m, int *n, double *a, int *lda, double *s, double *u, int *ldu,
                           double *vt, int *ldvt, double *work, int *lwork, int *info) {
    dgesvd_(jobu, jobvt, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, info);
}
