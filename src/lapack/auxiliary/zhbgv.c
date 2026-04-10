#include <blas_reference.h>
#include <stdlib.h>

extern void zpotrf_(char *uplo, int *n, double _Complex *a, int *lda, int *info);
extern void ztrsm_(char *side, char *uplo, char *trans, char *diag, int *m, int *n, double _Complex *alpha,
                   const double _Complex *a, int *lda, double _Complex *b, int *ldb);
extern void zheevd_(char *jobz, char *uplo, int *n, double _Complex *a, int *lda, double *w, double _Complex *work,
                    int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork, int *info);

static int fb_zhbgv_wants_vectors(char jobz) {
    return jobz == 'V' || jobz == 'v';
}

static int fb_zhbgv_valid_jobz(char jobz) {
    return jobz == 'N' || jobz == 'n' || jobz == 'V' || jobz == 'v';
}

static int fb_zhbgv_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static int fb_zhbgv_min_work(int n) {
    return (n > 0) ? n : 1;
}

static int fb_zhbgv_min_rwork(int n) {
    return (n > 0) ? (3 * n) : 1;
}

static int fb_zhbgv_internal_lwork(int n) {
    if (n <= 1) {
        return 1;
    }
    return (2 * n) + (n * n);
}

static int fb_zhbgv_internal_rwork(int n) {
    if (n <= 1) {
        return 1;
    }
    return 1 + (5 * n) + (2 * n * n);
}

static int fb_zhbgv_internal_iwork(int n) {
    if (n <= 1) {
        return 1;
    }
    return 3 + (5 * n);
}

static void fb_zhbgv_band_to_full_upper(double _Complex *dst, int lda, const double _Complex *ab, int ldab, int n,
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

static void fb_zhbgv_band_to_full_lower(double _Complex *dst, int lda, const double _Complex *ab, int ldab, int n,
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

LAPACK_AUX FBR_EXPORT void zhbgv_(char *jobz, char *uplo, int *n, int *ka, int *kb, double _Complex *ab, int *ldab,
                                  double _Complex *bb, int *ldbb, double *w, double _Complex *z, int *ldz,
                                  double _Complex *work, double *rwork, int *info) {
    const int nn = *n;
    const int want_vectors = fb_zhbgv_wants_vectors(*jobz);
    const int min_dim = (nn > 1) ? nn : 1;
    const int min_ldz = want_vectors ? min_dim : 1;
    const int min_work = fb_zhbgv_min_work(nn);
    const int min_rwork = fb_zhbgv_min_rwork(nn);
    const int internal_lwork = fb_zhbgv_internal_lwork(nn);
    const int internal_rwork = fb_zhbgv_internal_rwork(nn);
    int problem_size = nn;
    int full_lda = min_dim;
    int eig_lwork = internal_lwork;
    int eig_lrwork = internal_rwork;
    int eig_liwork = fb_zhbgv_internal_iwork(nn);
    char solver_uplo = 'U';
    char side_left = 'L';
    char side_right = 'R';
    char trans_conj = 'C';
    char trans_none = 'N';
    char diag_nonunit = 'N';
    double _Complex alpha = 1.0 + (0.0 * _Complex_I);
    double _Complex *full_a = NULL;
    double _Complex *full_b = NULL;
    double _Complex *eig_work = NULL;
    double *eig_rwork = NULL;
    int *eig_iwork = NULL;

    *info = 0;

    if (!fb_zhbgv_valid_jobz(*jobz)) {
        *info = -1;
        return;
    }
    if (!fb_zhbgv_valid_uplo(*uplo)) {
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
    if (*kb < 0 || *kb > *ka) {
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
    if (work == NULL || rwork == NULL) {
        *info = -100;
        return;
    }
    if (nn > 0) {
        work[0] = (double)min_work + (0.0 * _Complex_I);
        rwork[0] = (double)min_rwork;
    }
    if (nn == 0) {
        return;
    }

    full_a = (double _Complex *)calloc((size_t)full_lda * (size_t)nn, sizeof(double _Complex));
    full_b = (double _Complex *)calloc((size_t)full_lda * (size_t)nn, sizeof(double _Complex));
    eig_work = (double _Complex *)calloc((size_t)internal_lwork, sizeof(double _Complex));
    eig_rwork = (double *)calloc((size_t)internal_rwork, sizeof(double));
    eig_iwork = (int *)calloc((size_t)eig_liwork, sizeof(int));
    if (full_a == NULL || full_b == NULL || eig_work == NULL || eig_rwork == NULL || eig_iwork == NULL) {
        free(full_a);
        free(full_b);
        free(eig_work);
        free(eig_rwork);
        free(eig_iwork);
        *info = -100;
        return;
    }

    if (*uplo == 'U' || *uplo == 'u') {
        fb_zhbgv_band_to_full_upper(full_a, full_lda, ab, *ldab, nn, *ka);
        fb_zhbgv_band_to_full_upper(full_b, full_lda, bb, *ldbb, nn, *kb);
    } else {
        fb_zhbgv_band_to_full_lower(full_a, full_lda, ab, *ldab, nn, *ka);
        fb_zhbgv_band_to_full_lower(full_b, full_lda, bb, *ldbb, nn, *kb);
    }

    zpotrf_(&solver_uplo, &problem_size, full_b, &full_lda, info);
    if (*info != 0) {
        *info = nn + *info;
    } else {
        ztrsm_(&side_left, &solver_uplo, &trans_conj, &diag_nonunit, &problem_size, &problem_size, &alpha, full_b,
               &full_lda, full_a, &full_lda);
        ztrsm_(&side_right, &solver_uplo, &trans_none, &diag_nonunit, &problem_size, &problem_size, &alpha, full_b,
               &full_lda, full_a, &full_lda);
        zheevd_(jobz, &solver_uplo, &problem_size, full_a, &full_lda, w, eig_work, &eig_lwork, eig_rwork, &eig_lrwork,
                eig_iwork, &eig_liwork, info);
    }

    if (*info == 0 && want_vectors) {
        int col;

        ztrsm_(&side_left, &solver_uplo, &trans_none, &diag_nonunit, &problem_size, &problem_size, &alpha, full_b,
               &full_lda, full_a, &full_lda);

        for (col = 0; col < nn; col++) {
            int row;

            for (row = 0; row < nn; row++) {
                z[row + (col * (*ldz))] = full_a[row + (col * full_lda)];
            }
        }
    }

    free(full_a);
    free(full_b);
    free(eig_work);
    free(eig_rwork);
    free(eig_iwork);
}
