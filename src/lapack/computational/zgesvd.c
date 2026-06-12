/*
 * C23 implementation of zgesvd (double complex SVD)
 */
#include <blas_reference.h>

extern void zgebrd_(int *m, int *n, double _Complex *a, int *lda, double *d, double *e, double _Complex *tauq,
                    double _Complex *taup, double _Complex *work, int *lwork, int *info);
extern void dbdsqr_(const char *uplo, const int *n, const int *ncvt, const int *nru, const int *ncc, double *d,
                    double *e, double *vt, const int *ldvt, double *u, const int *ldu, double *c, const int *ldc,
                    double *work, int *info);

static int fb_zgesvd_valid_job(char job) {
    return job == 'A' || job == 'a' || job == 'S' || job == 's' || job == 'O' || job == 'o' || job == 'N' || job == 'n';
}

static int fb_zgesvd_ldu_min(char jobu, int m, int minmn) {
    if (jobu == 'N' || jobu == 'n') {
        return 1;
    }
    return (jobu == 'A' || jobu == 'a') ? (m > 1 ? m : 1) : (minmn > 1 ? minmn : 1);
}

static int fb_zgesvd_ldvt_min(char jobvt, int n, int minmn) {
    if (jobvt == 'N' || jobvt == 'n') {
        return 1;
    }
    return (jobvt == 'A' || jobvt == 'a') ? (n > 1 ? n : 1) : (minmn > 1 ? minmn : 1);
}

FBR_EXPORT void zgesvd_(char *jobu, char *jobvt, int *m, int *n, double _Complex *a, int *lda,
             double *s, double _Complex *u, int *ldu, double _Complex *vt, int *ldvt,
             double _Complex *work, int *lwork, double *rwork, int *info) {
    (void)rwork;

    int mm = *m, nn = *n;
    int minmn = (mm < nn) ? mm : nn;
    int min_work = (5 * minmn) + 1;
    int zero = 0;
    char uplo = (mm >= nn) ? 'U' : 'L';
    *info = 0;

    if (!fb_zgesvd_valid_job(*jobu)) {
        *info = -1;
        return;
    }
    if (!fb_zgesvd_valid_job(*jobvt)) {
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
    if (*ldu < fb_zgesvd_ldu_min(*jobu, mm, minmn)) {
        *info = -9;
        return;
    }
    if (*ldvt < fb_zgesvd_ldvt_min(*jobvt, nn, minmn)) {
        *info = -11;
        return;
    }
    if (*lwork == -1) {
        if (work != NULL) {
            work[0] = (double _Complex)(min_work > 1 ? min_work : 1);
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

    double e_arr[1024];
    double _Complex tauq_buf[1024];
    double _Complex taup_buf[1024];
    double _Complex work_brd[4096];
    int lwork_brd = 4096;
    int info_brd = 0;
    zgebrd_(m, n, a, lda, s, e_arr, tauq_buf, taup_buf, work_brd, &lwork_brd, &info_brd);
    if (info_brd != 0) {
        *info = info_brd;
        return;
    }

    double bdsqr_work[4096];
    double dummy_mat[1] = {0.0};
    int one = 1;
    dbdsqr_(&uplo, &minmn, &zero, &zero, &zero, s, e_arr, dummy_mat, &one, dummy_mat, &one, dummy_mat, &one, bdsqr_work,
            info);

    if (*info == 0) {
        for (int i = 0; i < minmn - 1; i++) {
            for (int j = i + 1; j < minmn; j++) {
                if (s[j] > s[i]) {
                    double tmp = s[i];
                    s[i] = s[j];
                    s[j] = tmp;
                }
            }
        }
    }
}

