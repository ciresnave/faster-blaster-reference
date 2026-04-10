#include <blas_reference.h>
#include <stdlib.h>

extern void cheevx_(const char *jobz, const char *range, const char *uplo, int *n, float _Complex *a, int *lda,
                    float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w, float _Complex *z,
                    int *ldz, float _Complex *work, int *lwork, float *rwork, int *iwork, int *ifail, int *info);

static int fb_chpevx_wants_vectors(char jobz) {
    return jobz == 'V' || jobz == 'v';
}

static int fb_chpevx_valid_jobz(char jobz) {
    return jobz == 'N' || jobz == 'n' || jobz == 'V' || jobz == 'v';
}

static int fb_chpevx_valid_range(char range) {
    return range == 'A' || range == 'a' || range == 'V' || range == 'v' || range == 'I' || range == 'i';
}

static int fb_chpevx_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static int fb_chpevx_min_lwork(int n, int want_vectors) {
    if (n <= 1) {
        return 1;
    }
    return want_vectors ? ((2 * n) + (n * n)) : (n + 1);
}

static int fb_chpevx_min_lrwork(int n, int want_vectors) {
    if (n <= 1) {
        return 1;
    }
    return want_vectors ? (1 + (5 * n) + (2 * n * n)) : n;
}

static int fb_chpevx_min_iwork(int n, int want_vectors) {
    if (n <= 1) {
        return 1;
    }
    return want_vectors ? (3 + (5 * n)) : 1;
}

static void fb_chpevx_unpack_upper(float _Complex *dst, int lda, const float _Complex *ap, int n) {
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

static void fb_chpevx_unpack_lower(float _Complex *dst, int lda, const float _Complex *ap, int n) {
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

LAPACK_AUX FBR_EXPORT void chpevx_(char *jobz, char *range, char *uplo, int *n, float _Complex *ap, float *vl,
                                   float *vu, int *il, int *iu, float *abstol, int *m, float *w, float _Complex *z,
                                   int *ldz, float _Complex *work, float *rwork, int *iwork, int *ifail, int *info) {
    const int nn = *n;
    const int want_vectors = fb_chpevx_wants_vectors(*jobz);
    const int min_dim = (nn > 1) ? nn : 1;
    const int min_ldz = want_vectors ? min_dim : 1;
    const int full_lwork = fb_chpevx_min_lwork(nn, want_vectors);
    const int full_lrwork = fb_chpevx_min_lrwork(nn, want_vectors);
    const int full_iwork = fb_chpevx_min_iwork(nn, want_vectors);
    float _Complex *full_a = NULL;
    float _Complex *full_work = NULL;
    float *full_rwork = NULL;
    int *full_iwork_buf = NULL;
    int full_lda = min_dim;
    int full_lwork_var = full_lwork;

    (void)work;
    (void)rwork;
    (void)iwork;
    *info = 0;
    *m = 0;

    if (!fb_chpevx_valid_jobz(*jobz)) {
        *info = -1;
        return;
    }
    if (!fb_chpevx_valid_range(*range)) {
        *info = -2;
        return;
    }
    if (!fb_chpevx_valid_uplo(*uplo)) {
        *info = -3;
        return;
    }
    if (nn < 0) {
        *info = -4;
        return;
    }
    if ((*range == 'V' || *range == 'v') && nn > 0 && *vu <= *vl) {
        *info = -7;
        return;
    }
    if ((*range == 'I' || *range == 'i') && nn > 0) {
        if (*il < 1 || *il > nn) {
            *info = -8;
            return;
        }
        if (*iu < *il || *iu > nn) {
            *info = -9;
            return;
        }
    }
    if (*ldz < min_ldz) {
        *info = -14;
        return;
    }
    if (nn == 0) {
        return;
    }

    full_a = (float _Complex *)calloc((size_t)full_lda * (size_t)nn, sizeof(float _Complex));
    full_work = (float _Complex *)malloc(sizeof(float _Complex) * full_lwork);
    full_rwork = (float *)malloc(sizeof(float) * full_lrwork);
    full_iwork_buf = (int *)malloc(sizeof(int) * full_iwork);
    if (full_a == NULL || full_work == NULL || full_rwork == NULL || full_iwork_buf == NULL) {
        free(full_a);
        free(full_work);
        free(full_rwork);
        free(full_iwork_buf);
        *info = -100;
        return;
    }

    if (*uplo == 'U' || *uplo == 'u') {
        fb_chpevx_unpack_upper(full_a, full_lda, ap, nn);
    } else {
        fb_chpevx_unpack_lower(full_a, full_lda, ap, nn);
    }

    cheevx_(jobz, range, uplo, n, full_a, &full_lda, vl, vu, il, iu, abstol, m, w, z, ldz, full_work, &full_lwork_var,
            full_rwork, full_iwork_buf, ifail, info);

    free(full_a);
    free(full_work);
    free(full_rwork);
    free(full_iwork_buf);
}
