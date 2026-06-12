#include <blas_reference.h>
#include <stdlib.h>

extern void ssyevd_(const char *jobz, const char *uplo, const int *n, float *a, const int *lda, float *w, float *work,
                    const int *lwork, int *iwork, const int *liwork, int *info);

static int fb_ssbevd_wants_vectors(char jobz) {
    return jobz == 'V' || jobz == 'v';
}

static int fb_ssbevd_valid_jobz(char jobz) {
    return jobz == 'N' || jobz == 'n' || jobz == 'V' || jobz == 'v';
}

static int fb_ssbevd_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static int fb_ssbevd_min_lwork(int n, int want_vectors) {
    if (n <= 1) {
        return 1;
    }
    return want_vectors ? ((5 * n) + 1 + (2 * n * n)) : (2 * n);
}

static int fb_ssbevd_min_liwork(int n, int want_vectors) {
    if (n <= 1) {
        return 1;
    }
    return want_vectors ? ((5 * n) + 3) : 1;
}

static void fb_ssbevd_band_to_full_upper(float *dst, int lda, const float *ab, int ldab, int n, int kd) {
    for (int col = 0; col < n; ++col) {
        const int row_start = (col > kd) ? (col - kd) : 0;

        for (int row = row_start; row <= col; ++row) {
            const float value = ab[(kd + row - col) + (col * ldab)];
            dst[row + (col * lda)] = value;
            dst[col + (row * lda)] = value;
        }
    }
}

static void fb_ssbevd_band_to_full_lower(float *dst, int lda, const float *ab, int ldab, int n, int kd) {
    for (int col = 0; col < n; ++col) {
        const int row_end = ((col + kd) < (n - 1)) ? (col + kd) : (n - 1);

        for (int row = col; row <= row_end; ++row) {
            const float value = ab[(row - col) + (col * ldab)];
            dst[row + (col * lda)] = value;
            dst[col + (row * lda)] = value;
        }
    }
}

LAPACK_AUX FBR_EXPORT void ssbevd_(char *jobz, char *uplo, int *n, int *kd, float *ab, int *ldab, float *w, float *z,
                                   int *ldz, float *work, int *lwork, int *iwork, int *liwork, int *info) {
    const int nn = *n;
    const int want_vectors = fb_ssbevd_wants_vectors(*jobz);
    const int min_dim = (nn > 1) ? nn : 1;
    const int min_ldz = want_vectors ? min_dim : 1;
    const int required_lwork = fb_ssbevd_min_lwork(nn, want_vectors);
    const int required_liwork = fb_ssbevd_min_liwork(nn, want_vectors);
    int full_lwork = required_lwork;
    int full_liwork = required_liwork;
    int query_lwork = -1;
    int query_liwork = -1;
    int full_lda = min_dim;
    float work_query[1] = {0.0F};
    int iwork_query[1] = {0};
    float *full_a = NULL;
    float *full_work = NULL;
    int *full_iwork = NULL;

    *info = 0;

    if (!fb_ssbevd_valid_jobz(*jobz)) {
        *info = -1;
        return;
    }
    if (!fb_ssbevd_valid_uplo(*uplo)) {
        *info = -2;
        return;
    }
    if (nn < 0) {
        *info = -3;
        return;
    }
    if (*kd < 0) {
        *info = -4;
        return;
    }
    if (*ldab < (*kd + 1)) {
        *info = -6;
        return;
    }
    if (*ldz < min_ldz) {
        *info = -9;
        return;
    }

    if (work != NULL) {
        work[0] = (float)required_lwork;
    }
    if (iwork != NULL) {
        iwork[0] = required_liwork;
    }
    if (*lwork == -1 || *liwork == -1) {
        return;
    }
    if (*lwork < required_lwork) {
        *info = -11;
        return;
    }
    if (*liwork < required_liwork) {
        *info = -13;
        return;
    }
    if (nn == 0) {
        return;
    }
    if (nn == 1) {
        w[0] = (*uplo == 'U' || *uplo == 'u') ? ab[*kd] : ab[0];
        if (want_vectors) {
            z[0] = 1.0F;
        }
        return;
    }

    full_a = (float *)calloc((size_t)full_lda * (size_t)nn, sizeof(float));
    if (full_a == NULL) {
        *info = -100;
        return;
    }

    ssyevd_(jobz, uplo, n, full_a, &full_lda, w, work_query, &query_lwork, iwork_query, &query_liwork, info);
    if (*info == 0) {
        if ((int)work_query[0] > full_lwork) {
            full_lwork = (int)work_query[0];
        }
        if (iwork_query[0] > full_liwork) {
            full_liwork = iwork_query[0];
        }
    }
    *info = 0;

    full_work = (float *)malloc(sizeof(float) * (size_t)full_lwork);
    full_iwork = (int *)malloc(sizeof(int) * (size_t)full_liwork);
    if (full_work == NULL || full_iwork == NULL) {
        free(full_a);
        free(full_work);
        free(full_iwork);
        *info = -100;
        return;
    }

    if (*uplo == 'U' || *uplo == 'u') {
        fb_ssbevd_band_to_full_upper(full_a, full_lda, ab, *ldab, nn, *kd);
    } else {
        fb_ssbevd_band_to_full_lower(full_a, full_lda, ab, *ldab, nn, *kd);
    }

    ssyevd_(jobz, uplo, n, full_a, &full_lda, w, full_work, &full_lwork, full_iwork, &full_liwork, info);
    if (*info == 0 && want_vectors) {
        for (int col = 0; col < nn; ++col) {
            for (int row = 0; row < nn; ++row) {
                z[row + (col * (*ldz))] = full_a[row + (col * full_lda)];
            }
        }
    }

    free(full_a);
    free(full_work);
    free(full_iwork);
}
