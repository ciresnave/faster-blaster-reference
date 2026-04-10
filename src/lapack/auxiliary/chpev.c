#include <blas_reference.h>
#include <stdlib.h>

extern void cheevd_(const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda, float *w,
                    float _Complex *work, int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork, int *info);

static int fb_chpev_wants_vectors(char jobz) {
    return jobz == 'V' || jobz == 'v';
}

static int fb_chpev_valid_jobz(char jobz) {
    return jobz == 'N' || jobz == 'n' || jobz == 'V' || jobz == 'v';
}

static int fb_chpev_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static int fb_chpev_min_lwork(int n, int want_vectors) {
    if (n <= 1) {
        return 1;
    }
    return want_vectors ? ((2 * n) + (n * n)) : (n + 1);
}

static int fb_chpev_min_lrwork(int n, int want_vectors) {
    if (n <= 1) {
        return 1;
    }
    return want_vectors ? (1 + (5 * n) + (2 * n * n)) : n;
}

static int fb_chpev_min_liwork(int n, int want_vectors) {
    if (n <= 1) {
        return 1;
    }
    return want_vectors ? (3 + (5 * n)) : 1;
}

static void fb_chpev_unpack_upper(float _Complex *dst, int lda, const float _Complex *ap, int n) {
    int index = 0;
    int col;

    for (col = 0; col < n; col++) {
        int row;

        for (row = 0; row <= col; row++) {
            const float _Complex value = ap[index++];
            dst[row + (col * lda)] = value;
            dst[col + (row * lda)] = (row == col) ? value : conjf(value);
        }
    }
}

static void fb_chpev_unpack_lower(float _Complex *dst, int lda, const float _Complex *ap, int n) {
    int index = 0;
    int col;

    for (col = 0; col < n; col++) {
        int row;

        for (row = col; row < n; row++) {
            const float _Complex value = ap[index++];
            dst[row + (col * lda)] = value;
            dst[col + (row * lda)] = (row == col) ? value : conjf(value);
        }
    }
}

LAPACK_AUX FBR_EXPORT void chpev_(char *jobz, char *uplo, int *n, float _Complex *ap, float *w, float _Complex *z,
                                  int *ldz, float _Complex *work, float *rwork, int *info) {
    const int nn = *n;
    const int want_vectors = fb_chpev_wants_vectors(*jobz);
    const int min_dim = (nn > 1) ? nn : 1;
    const int min_ldz = want_vectors ? min_dim : 1;
    const int full_lwork = fb_chpev_min_lwork(nn, want_vectors);
    const int full_lrwork = fb_chpev_min_lrwork(nn, want_vectors);
    const int full_liwork = fb_chpev_min_liwork(nn, want_vectors);
    float _Complex *full_a = NULL;
    float _Complex *full_work = NULL;
    float *full_rwork = NULL;
    int *full_iwork = NULL;
    int full_lda = min_dim;
    int full_lwork_var = full_lwork;
    int full_lrwork_var = full_lrwork;
    int full_liwork_var = full_liwork;

    (void)work;
    (void)rwork;
    *info = 0;

    if (!fb_chpev_valid_jobz(*jobz)) {
        *info = -1;
        return;
    }
    if (!fb_chpev_valid_uplo(*uplo)) {
        *info = -2;
        return;
    }
    if (nn < 0) {
        *info = -3;
        return;
    }
    if (*ldz < min_ldz) {
        *info = -7;
        return;
    }
    if (nn == 0) {
        return;
    }
    if (nn == 1) {
        w[0] = __real__ ap[0];
        if (want_vectors) {
            z[0] = 1.0F + (0.0F * _Complex_I);
        }
        return;
    }

    full_a = (float _Complex *)calloc((size_t)full_lda * (size_t)nn, sizeof(float _Complex));
    full_work = (float _Complex *)malloc(sizeof(float _Complex) * full_lwork);
    full_rwork = (float *)malloc(sizeof(float) * full_lrwork);
    full_iwork = (int *)malloc(sizeof(int) * full_liwork);
    if (full_a == NULL || full_work == NULL || full_rwork == NULL || full_iwork == NULL) {
        free(full_a);
        free(full_work);
        free(full_rwork);
        free(full_iwork);
        *info = -100;
        return;
    }

    if (*uplo == 'U' || *uplo == 'u') {
        fb_chpev_unpack_upper(full_a, full_lda, ap, nn);
    } else {
        fb_chpev_unpack_lower(full_a, full_lda, ap, nn);
    }

    cheevd_(jobz, uplo, n, full_a, &full_lda, w, full_work, &full_lwork_var, full_rwork, &full_lrwork_var, full_iwork,
            &full_liwork_var, info);
    if (*info == 0 && want_vectors) {
        int col;

        for (col = 0; col < nn; col++) {
            int row;

            for (row = 0; row < nn; row++) {
                z[row + (col * (*ldz))] = full_a[row + (col * full_lda)];
            }
        }
    }

    free(full_a);
    free(full_work);
    free(full_rwork);
    free(full_iwork);
}
