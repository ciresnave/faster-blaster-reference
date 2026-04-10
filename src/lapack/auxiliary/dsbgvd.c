#include <blas_reference.h>

#include <stdlib.h>

extern int dsygv_ref(int itype, char jobz, char uplo, int n, double *a, int lda, double *b, int ldb, double *w,
                     double *work, int lwork, int *info);

static int fb_dsbgvd_wants_vectors(char jobz) {
    return jobz == 'V' || jobz == 'v';
}

static int fb_dsbgvd_valid_jobz(char jobz) {
    return jobz == 'N' || jobz == 'n' || jobz == 'V' || jobz == 'v';
}

static int fb_dsbgvd_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static int fb_dsbgvd_min_lwork(int n, int want_vectors) {
    if (n <= 1) {
        return 1;
    }
    return want_vectors ? (1 + (6 * n) + (2 * n * n)) : (3 * n);
}

static int fb_dsbgvd_min_liwork(int n, int want_vectors) {
    if (n <= 1) {
        return 1;
    }
    return want_vectors ? (3 + (5 * n)) : 1;
}

static void fb_dsbgvd_band_to_full_upper(double *dst, int lda, const double *ab, int ldab, int n, int kd) {
    int col;

    for (col = 0; col < n; col++) {
        int row_start = (col > kd) ? (col - kd) : 0;
        int row;

        for (row = row_start; row <= col; row++) {
            const double value = ab[(kd + row - col) + (col * ldab)];

            dst[row + (col * lda)] = value;
            dst[col + (row * lda)] = value;
        }
    }
}

static void fb_dsbgvd_band_to_full_lower(double *dst, int lda, const double *ab, int ldab, int n, int kd) {
    int col;

    for (col = 0; col < n; col++) {
        int row_end = ((col + kd) < (n - 1)) ? (col + kd) : (n - 1);
        int row;

        for (row = col; row <= row_end; row++) {
            const double value = ab[(row - col) + (col * ldab)];

            dst[row + (col * lda)] = value;
            dst[col + (row * lda)] = value;
        }
    }
}

LAPACK_AUX FBR_EXPORT void dsbgvd_(char *jobz, char *uplo, int *n, int *ka, int *kb, double *ab, int *ldab, double *bb,
                                   int *ldbb, double *w, double *z, int *ldz, double *work, int *lwork, int *iwork,
                                   int *liwork, int *info) {
    const int nn = *n;
    const int want_vectors = fb_dsbgvd_wants_vectors(*jobz);
    const int min_dim = (nn > 1) ? nn : 1;
    const int min_ldz = want_vectors ? min_dim : 1;
    const int min_lwork = fb_dsbgvd_min_lwork(nn, want_vectors);
    const int min_liwork = fb_dsbgvd_min_liwork(nn, want_vectors);
    int full_lda = min_dim;
    double *full_a = NULL;
    double *full_b = NULL;

    *info = 0;

    if (!fb_dsbgvd_valid_jobz(*jobz)) {
        *info = -1;
        return;
    }
    if (!fb_dsbgvd_valid_uplo(*uplo)) {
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

    if (work != NULL) {
        work[0] = (double)min_lwork;
    }
    if (iwork != NULL) {
        iwork[0] = min_liwork;
    }
    if (*lwork == -1 || *liwork == -1) {
        return;
    }
    if (*lwork < min_lwork) {
        *info = -14;
        return;
    }
    if (*liwork < min_liwork) {
        *info = -16;
        return;
    }
    if (work == NULL || iwork == NULL) {
        *info = -100;
        return;
    }
    if (nn == 0) {
        return;
    }

    full_a = (double *)calloc((size_t)full_lda * (size_t)nn, sizeof(double));
    full_b = (double *)calloc((size_t)full_lda * (size_t)nn, sizeof(double));
    if (full_a == NULL || full_b == NULL) {
        free(full_a);
        free(full_b);
        *info = -100;
        return;
    }

    if (*uplo == 'U' || *uplo == 'u') {
        fb_dsbgvd_band_to_full_upper(full_a, full_lda, ab, *ldab, nn, *ka);
        fb_dsbgvd_band_to_full_upper(full_b, full_lda, bb, *ldbb, nn, *kb);
    } else {
        fb_dsbgvd_band_to_full_lower(full_a, full_lda, ab, *ldab, nn, *ka);
        fb_dsbgvd_band_to_full_lower(full_b, full_lda, bb, *ldbb, nn, *kb);
    }

    dsygv_ref(1, *jobz, 'U', nn, full_a, full_lda, full_b, full_lda, w, work, *lwork, info);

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
    free(full_b);
}
