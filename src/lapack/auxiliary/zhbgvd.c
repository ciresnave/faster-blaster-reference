#include <blas_reference.h>
#include <stdlib.h>

extern void zpotrf_(char *uplo, int *n, double _Complex *a, int *lda, int *info);
extern void ztrsm_(char *side, char *uplo, char *trans, char *diag, int *m, int *n, double _Complex *alpha,
                   const double _Complex *a, int *lda, double _Complex *b, int *ldb);
extern void zheevd_(char *jobz, char *uplo, int *n, double _Complex *a, int *lda, double *w, double _Complex *work,
                    int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork, int *info);

static int fb_zhbgvd_wants_vectors(char jobz) {
    return jobz == 'V' || jobz == 'v';
}

static int fb_zhbgvd_valid_jobz(char jobz) {
    return jobz == 'N' || jobz == 'n' || jobz == 'V' || jobz == 'v';
}

static int fb_zhbgvd_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static int fb_zhbgvd_min_lwork(int n, int want_vectors) {
    if (n <= 1) {
        return 1;
    }
    return want_vectors ? ((2 * n) + (n * n)) : (n + 1);
}

static int fb_zhbgvd_min_lrwork(int n, int want_vectors) {
    if (n <= 1) {
        return 1;
    }
    return want_vectors ? (1 + (5 * n) + (2 * n * n)) : n;
}

static int fb_zhbgvd_min_liwork(int n, int want_vectors) {
    if (n <= 1) {
        return 1;
    }
    return want_vectors ? (3 + (5 * n)) : 1;
}

static void fb_zhbgvd_band_to_full_upper(double _Complex *dst, int lda, const double _Complex *ab, int ldab, int n,
                                         int kd) {
    int col;

    for (col = 0; col < n; col++) {
        int row_start = (col > kd) ? (col - kd) : 0;
        int row;

        for (row = row_start; row <= col; row++) {
            const double _Complex value = ab[(kd + row - col) + (col * ldab)];

            dst[row + (col * lda)] = value;
            dst[col + (row * lda)] = (row == col) ? value : conj(value);
        }
    }
}

static void fb_zhbgvd_band_to_full_lower(double _Complex *dst, int lda, const double _Complex *ab, int ldab, int n,
                                         int kd) {
    int col;

    for (col = 0; col < n; col++) {
        int row_end = ((col + kd) < (n - 1)) ? (col + kd) : (n - 1);
        int row;

        for (row = col; row <= row_end; row++) {
            const double _Complex value = ab[(row - col) + (col * ldab)];

            dst[row + (col * lda)] = value;
            dst[col + (row * lda)] = (row == col) ? value : conj(value);
        }
    }
}

LAPACK_AUX FBR_EXPORT void zhbgvd_(char *jobz, char *uplo, int *n, int *ka, int *kb, double _Complex *ab, int *ldab,
                                   double _Complex *bb, int *ldbb, double *w, double _Complex *z, int *ldz,
                                   double _Complex *work, int *lwork, double *rwork, int *lrwork, int *iwork,
                                   int *liwork, int *info) {
    const int nn = *n;
    const int want_vectors = fb_zhbgvd_wants_vectors(*jobz);
    const int min_dim = (nn > 1) ? nn : 1;
    const int min_ldz = want_vectors ? min_dim : 1;
    const int full_lwork = fb_zhbgvd_min_lwork(nn, want_vectors);
    const int full_lrwork = fb_zhbgvd_min_lrwork(nn, want_vectors);
    const int full_liwork = fb_zhbgvd_min_liwork(nn, want_vectors);
    int full_lda = min_dim;
    char solver_uplo = 'U';
    char side_left = 'L';
    char side_right = 'R';
    char trans_conj = 'C';
    char trans_none = 'N';
    char diag_nonunit = 'N';
    double _Complex alpha = 1.0 + (0.0 * _Complex_I);
    double _Complex *full_a = NULL;
    double _Complex *full_b = NULL;

    *info = 0;

    if (!fb_zhbgvd_valid_jobz(*jobz)) {
        *info = -1;
        return;
    }
    if (!fb_zhbgvd_valid_uplo(*uplo)) {
        *info = -2;
        return;
    }
    if (nn < 0) {
        *info = -3;
        return;
    }
    if (*ka < 0) {
        *info = -4;
        return;
    }
    if (*kb < 0) {
        *info = -5;
        return;
    }
    if (*ldab < (*ka + 1)) {
        *info = -7;
        return;
    }
    if (*ldbb < (*kb + 1)) {
        *info = -9;
        return;
    }
    if (*ldz < min_ldz) {
        *info = -12;
        return;
    }

    if (work != NULL) {
        work[0] = (double)full_lwork + (0.0 * _Complex_I);
    }
    if (rwork != NULL) {
        rwork[0] = (double)full_lrwork;
    }
    if (iwork != NULL) {
        iwork[0] = full_liwork;
    }
    if (*lwork == -1 || *lrwork == -1 || *liwork == -1) {
        return;
    }
    if (*lwork < full_lwork) {
        *info = -14;
        return;
    }
    if (*lrwork < full_lrwork) {
        *info = -16;
        return;
    }
    if (*liwork < full_liwork) {
        *info = -18;
        return;
    }
    if (nn == 0) {
        return;
    }

    full_a = (double _Complex *)calloc((size_t)full_lda * (size_t)nn, sizeof(double _Complex));
    full_b = (double _Complex *)calloc((size_t)full_lda * (size_t)nn, sizeof(double _Complex));
    if (full_a == NULL || full_b == NULL) {
        free(full_a);
        free(full_b);
        *info = -100;
        return;
    }

    if (*uplo == 'U' || *uplo == 'u') {
        fb_zhbgvd_band_to_full_upper(full_a, full_lda, ab, *ldab, nn, *ka);
        fb_zhbgvd_band_to_full_upper(full_b, full_lda, bb, *ldbb, nn, *kb);
    } else {
        fb_zhbgvd_band_to_full_lower(full_a, full_lda, ab, *ldab, nn, *ka);
        fb_zhbgvd_band_to_full_lower(full_b, full_lda, bb, *ldbb, nn, *kb);
    }

    zpotrf_(&solver_uplo, n, full_b, &full_lda, info);
    if (*info == 0) {
        ztrsm_(&side_left, &solver_uplo, &trans_conj, &diag_nonunit, n, n, &alpha, full_b, &full_lda, full_a,
               &full_lda);
        ztrsm_(&side_right, &solver_uplo, &trans_none, &diag_nonunit, n, n, &alpha, full_b, &full_lda, full_a,
               &full_lda);
        zheevd_(jobz, &solver_uplo, n, full_a, &full_lda, w, work, lwork, rwork, lrwork, iwork, liwork, info);
    }

    if (*info == 0 && want_vectors) {
        int col;

        ztrsm_(&side_left, &solver_uplo, &trans_none, &diag_nonunit, n, n, &alpha, full_b, &full_lda, full_a,
               &full_lda);

        for (col = 0; col < nn; col++) {
            int row;

            for (row = 0; row < nn; row++) {
                z[row + (col * (*ldz))] = full_a[row + (col * full_lda)];
            }
        }
    }

    free(full_a);
    free(full_b);
}
