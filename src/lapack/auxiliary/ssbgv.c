#include <blas_reference.h>

#include <stdlib.h>

extern int ssygv_ref(int itype, char jobz, char uplo, int n, float *a, int lda, float *b, int ldb, float *w,
                     float *work, int lwork, int *info);

static int fb_ssbgv_wants_vectors(char jobz) {
    return jobz == 'V' || jobz == 'v';
}

static int fb_ssbgv_valid_jobz(char jobz) {
    return jobz == 'N' || jobz == 'n' || jobz == 'V' || jobz == 'v';
}

static int fb_ssbgv_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static int fb_ssbgv_min_work(int n) {
    return (n > 0) ? (3 * n) : 1;
}

static void fb_ssbgv_band_to_full_upper(float *dst, int lda, const float *ab, int ldab, int n, int kd) {
    int col;

    for (col = 0; col < n; col++) {
        int row_start = (col > kd) ? (col - kd) : 0;
        int row;

        for (row = row_start; row <= col; row++) {
            const float value = ab[(kd + row - col) + (col * ldab)];

            dst[row + (col * lda)] = value;
            dst[col + (row * lda)] = value;
        }
    }
}

static void fb_ssbgv_band_to_full_lower(float *dst, int lda, const float *ab, int ldab, int n, int kd) {
    int col;

    for (col = 0; col < n; col++) {
        int row_end = ((col + kd) < (n - 1)) ? (col + kd) : (n - 1);
        int row;

        for (row = col; row <= row_end; row++) {
            const float value = ab[(row - col) + (col * ldab)];

            dst[row + (col * lda)] = value;
            dst[col + (row * lda)] = value;
        }
    }
}

LAPACK_AUX FBR_EXPORT void ssbgv_(char *jobz, char *uplo, int *n, int *ka, int *kb, float *ab, int *ldab, float *bb,
                                  int *ldbb, float *w, float *z, int *ldz, float *work, int *info) {
    const int nn = *n;
    const int want_vectors = fb_ssbgv_wants_vectors(*jobz);
    const int min_dim = (nn > 1) ? nn : 1;
    const int min_ldz = want_vectors ? min_dim : 1;
    const int min_work = fb_ssbgv_min_work(nn);
    int full_lda = min_dim;
    float *full_a = NULL;
    float *full_b = NULL;

    *info = 0;

    if (nn == 0) {
        return;
    }

    if (!fb_ssbgv_valid_jobz(*jobz)) {
        *info = -1;
        return;
    }
    if (!fb_ssbgv_valid_uplo(*uplo)) {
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
    if (work == NULL) {
        *info = -100;
        return;
    }
    if (nn > 0) {
        work[0] = (float)min_work;
    }
    if (nn == 0) {
        return;
    }

    full_a = (float *)calloc((size_t)full_lda * (size_t)nn, sizeof(float));
    full_b = (float *)calloc((size_t)full_lda * (size_t)nn, sizeof(float));
    if (full_a == NULL || full_b == NULL) {
        free(full_a);
        free(full_b);
        *info = -100;
        return;
    }

    if (*uplo == 'U' || *uplo == 'u') {
        fb_ssbgv_band_to_full_upper(full_a, full_lda, ab, *ldab, nn, *ka);
        fb_ssbgv_band_to_full_upper(full_b, full_lda, bb, *ldbb, nn, *kb);
    } else {
        fb_ssbgv_band_to_full_lower(full_a, full_lda, ab, *ldab, nn, *ka);
        fb_ssbgv_band_to_full_lower(full_b, full_lda, bb, *ldbb, nn, *kb);
    }

    ssygv_ref(1, *jobz, 'U', nn, full_a, full_lda, full_b, full_lda, w, work, min_work, info);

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
