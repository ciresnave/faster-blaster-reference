#include <blas_reference.h>
#include <stdlib.h>

extern void cpotrf_(char *uplo, int *n, float _Complex *a, int *lda, int *info);
extern void ctrsm_(char *side, char *uplo, char *trans, char *diag, int *m, int *n, float _Complex *alpha,
                   const float _Complex *a, int *lda, float _Complex *b, int *ldb);
extern void cheevd_(char *jobz, char *uplo, int *n, float _Complex *a, int *lda, float *w, float _Complex *work,
                    int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork, int *info);

static int fb_chbgv_wants_vectors(char jobz) {
    return jobz == 'V' || jobz == 'v';
}

static int fb_chbgv_valid_jobz(char jobz) {
    return jobz == 'N' || jobz == 'n' || jobz == 'V' || jobz == 'v';
}

static int fb_chbgv_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static int fb_chbgv_min_work(int n) {
    return (n > 0) ? n : 1;
}

static int fb_chbgv_min_rwork(int n) {
    return (n > 0) ? (3 * n) : 1;
}

static int fb_chbgv_internal_lwork(int n) {
    if (n <= 1) {
        return 1;
    }
    return (2 * n) + (n * n);
}

static int fb_chbgv_internal_rwork(int n) {
    if (n <= 1) {
        return 1;
    }
    return 1 + (5 * n) + (2 * n * n);
}

static int fb_chbgv_internal_iwork(int n) {
    if (n <= 1) {
        return 1;
    }
    return 3 + (5 * n);
}

static void fb_chbgv_band_to_full_upper(float _Complex *dst, int lda, const float _Complex *ab, int ldab, int n,
                                        int kd) {
    int col;

    for (col = 0; col < n; col++) {
        int row_start = (col > kd) ? (col - kd) : 0;
        int row;

        for (row = row_start; row <= col; row++) {
            const float _Complex value = ab[(kd + row - col) + (col * ldab)];

            dst[row + (col * lda)] = value;
            dst[col + (row * lda)] = (row == col) ? value : conjf(value);
        }
    }
}

static void fb_chbgv_band_to_full_lower(float _Complex *dst, int lda, const float _Complex *ab, int ldab, int n,
                                        int kd) {
    int col;

    for (col = 0; col < n; col++) {
        int row_end = ((col + kd) < (n - 1)) ? (col + kd) : (n - 1);
        int row;

        for (row = col; row <= row_end; row++) {
            const float _Complex value = ab[(row - col) + (col * ldab)];

            dst[row + (col * lda)] = value;
            dst[col + (row * lda)] = (row == col) ? value : conjf(value);
        }
    }
}

LAPACK_AUX FBR_EXPORT void chbgv_(char *jobz, char *uplo, int *n, int *ka, int *kb, float _Complex *ab, int *ldab,
                                  float _Complex *bb, int *ldbb, float *w, float _Complex *z, int *ldz,
                                  float _Complex *work, float *rwork, int *info) {
    const int nn = *n;
    const int want_vectors = fb_chbgv_wants_vectors(*jobz);
    const int min_dim = (nn > 1) ? nn : 1;
    const int min_ldz = want_vectors ? min_dim : 1;
    const int min_work = fb_chbgv_min_work(nn);
    const int min_rwork = fb_chbgv_min_rwork(nn);
    const int internal_lwork = fb_chbgv_internal_lwork(nn);
    const int internal_rwork = fb_chbgv_internal_rwork(nn);
    int problem_size = nn;
    int full_lda = min_dim;
    int eig_lwork = internal_lwork;
    int eig_lrwork = internal_rwork;
    int eig_liwork = fb_chbgv_internal_iwork(nn);
    char solver_uplo = 'U';
    char side_left = 'L';
    char side_right = 'R';
    char trans_conj = 'C';
    char trans_none = 'N';
    char diag_nonunit = 'N';
    float _Complex alpha = 1.0F + (0.0F * _Complex_I);
    float _Complex *full_a = NULL;
    float _Complex *full_b = NULL;
    float _Complex *eig_work = NULL;
    float *eig_rwork = NULL;
    int *eig_iwork = NULL;

    *info = 0;

    if (!fb_chbgv_valid_jobz(*jobz)) {
        *info = -1;
        return;
    }
    if (!fb_chbgv_valid_uplo(*uplo)) {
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
        work[0] = (float)min_work + (0.0F * _Complex_I);
        rwork[0] = (float)min_rwork;
    }
    if (nn == 0) {
        return;
    }

    full_a = (float _Complex *)calloc((size_t)full_lda * (size_t)nn, sizeof(float _Complex));
    full_b = (float _Complex *)calloc((size_t)full_lda * (size_t)nn, sizeof(float _Complex));
    eig_work = (float _Complex *)calloc((size_t)internal_lwork, sizeof(float _Complex));
    eig_rwork = (float *)calloc((size_t)internal_rwork, sizeof(float));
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
        fb_chbgv_band_to_full_upper(full_a, full_lda, ab, *ldab, nn, *ka);
        fb_chbgv_band_to_full_upper(full_b, full_lda, bb, *ldbb, nn, *kb);
    } else {
        fb_chbgv_band_to_full_lower(full_a, full_lda, ab, *ldab, nn, *ka);
        fb_chbgv_band_to_full_lower(full_b, full_lda, bb, *ldbb, nn, *kb);
    }

    cpotrf_(&solver_uplo, &problem_size, full_b, &full_lda, info);
    if (*info != 0) {
        *info = nn + *info;
    } else {
        ctrsm_(&side_left, &solver_uplo, &trans_conj, &diag_nonunit, &problem_size, &problem_size, &alpha, full_b,
               &full_lda, full_a, &full_lda);
        ctrsm_(&side_right, &solver_uplo, &trans_none, &diag_nonunit, &problem_size, &problem_size, &alpha, full_b,
               &full_lda, full_a, &full_lda);
        cheevd_(jobz, &solver_uplo, &problem_size, full_a, &full_lda, w, eig_work, &eig_lwork, eig_rwork, &eig_lrwork,
                eig_iwork, &eig_liwork, info);
    }

    if (*info == 0 && want_vectors) {
        int col;

        ctrsm_(&side_left, &solver_uplo, &trans_none, &diag_nonunit, &problem_size, &problem_size, &alpha, full_b,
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
