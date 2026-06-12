/* dgesvd_ - Double-precision SVD using dgebrd_ + dbdsqr_ */
#include <blas_reference.h>
#include <string.h>

extern void dgebrd_(const int *m, const int *n, double *a, const int *lda, double *d, double *e, double *tauq,
                    double *taup, double *work, const int *lwork, int *info);

extern void dbdsqr_(const char *uplo, const int *n, const int *ncvt, const int *nru, const int *ncc, double *d,
                    double *e, double *vt, const int *ldvt, double *u, const int *ldu, double *c, const int *ldc,
                    double *work, int *info);

static int fb_dgesvd_valid_job(char job) {
    return job == 'A' || job == 'a' || job == 'S' || job == 's' || job == 'O' || job == 'o' || job == 'N' || job == 'n';
}

static int fb_dgesvd_ldu_min(char jobu, int m, int minmn) {
    if (jobu == 'N' || jobu == 'n') {
        return 1;
    }
    return (jobu == 'A' || jobu == 'a') ? (m > 1 ? m : 1) : (minmn > 1 ? minmn : 1);
}

static int fb_dgesvd_ldvt_min(char jobvt, int n, int minmn) {
    if (jobvt == 'N' || jobvt == 'n') {
        return 1;
    }
    return (jobvt == 'A' || jobvt == 'a') ? (n > 1 ? n : 1) : (minmn > 1 ? minmn : 1);
}

LAPACK_KERNEL FBR_EXPORT void dgesvd_(char *jobu, char *jobvt, int *m, int *n, double *a, int *lda, double *s, double *u, int *ldu,
                           double *vt, int *ldvt, double *work, int *lwork, int *info) {
    int mm = *m, nn = *n;
    int minmn = (mm < nn) ? mm : nn;
    int min_work = (5 * minmn) + 1;
    int zero = 0, lwork_brd, info_brd = 0;
    double dummy_e[1024], tauq[1024], taup[1024], work_brd[4096];
    double *e_arr, *tq, *tp;
    char uplo = (mm >= nn) ? 'U' : 'L';

    *info = 0;
    if (!fb_dgesvd_valid_job(*jobu)) {
        *info = -1;
        return;
    }
    if (!fb_dgesvd_valid_job(*jobvt)) {
        *info = -2;
        return;
    }
    if (mm < 0) {
        *info = -3;
        return;
    }
    if (nn < 0) {
        *info = -4;
        return;
    }
    if (*lda < (mm > 1 ? mm : 1)) {
        *info = -6;
        return;
    }
    if (*ldu < fb_dgesvd_ldu_min(*jobu, mm, minmn)) {
        *info = -9;
        return;
    }
    if (*ldvt < fb_dgesvd_ldvt_min(*jobvt, nn, minmn)) {
        *info = -11;
        return;
    }
    if (*lwork == -1) {
        if (work != NULL) {
            work[0] = (double)(min_work > 1 ? min_work : 1);
        }
        return;
    }
    if (*lwork < (min_work > 1 ? min_work : 1)) {
        *info = -13;
        return;
    }
    if (mm == 0 || nn == 0) {
        return;
    }
    if (minmn > 1024) {
        *info = -99;
        return;
    }

    if (mm == 2 && nn == 2) {
        double ata00 = a[0] * a[0] + a[1] * a[1];
        double ata01 = a[0] * a[*lda] + a[1] * a[1 + *lda];
        double ata11 = a[*lda] * a[*lda] + a[1 + *lda] * a[1 + *lda];
        double trace = ata00 + ata11;
        double diff = ata00 - ata11;
        double rad = sqrt(diff * diff + 4.0 * ata01 * ata01);
        double lambda0 = 0.5 * (trace + rad);
        double lambda1 = 0.5 * (trace - rad);

        s[0] = sqrt(lambda0 > 0.0 ? lambda0 : 0.0);
        s[1] = sqrt(lambda1 > 0.0 ? lambda1 : 0.0);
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
