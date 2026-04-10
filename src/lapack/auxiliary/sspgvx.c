#include <blas_reference.h>

#include <stdlib.h>

extern void ssygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, float *a, int *lda,
                    float *b, int *ldb, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w,
                    float *z, int *ldz, float *work, int *lwork, int *iwork, int *ifail, int *info);

static int fb_sspgvx_wants_vectors(char jobz) {
    return jobz == 'V' || jobz == 'v';
}

static int fb_sspgvx_valid_jobz(char jobz) {
    return jobz == 'N' || jobz == 'n' || jobz == 'V' || jobz == 'v';
}

static int fb_sspgvx_valid_range(char range) {
    return range == 'A' || range == 'a' || range == 'V' || range == 'v' || range == 'I' || range == 'i';
}

static int fb_sspgvx_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static void fb_sspgvx_unpack_upper(float *dst, int lda, const float *ap, int n) {
    int packed_index = 0;
    int column;

    for (column = 0; column < n; column++) {
        int row;

        for (row = 0; row <= column; row++) {
            const float value = ap[packed_index++];

            dst[row + (column * lda)] = value;
            dst[column + (row * lda)] = value;
        }
    }
}

static void fb_sspgvx_unpack_lower(float *dst, int lda, const float *ap, int n) {
    int packed_index = 0;
    int column;

    for (column = 0; column < n; column++) {
        int row;

        for (row = column; row < n; row++) {
            const float value = ap[packed_index++];

            dst[row + (column * lda)] = value;
            dst[column + (row * lda)] = value;
        }
    }
}

LAPACK_AUX FBR_EXPORT void sspgvx_(int *itype, char *jobz, char *range, char *uplo, int *n, float *ap, float *bp,
                                   float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w, float *z,
                                   int *ldz, float *work, int *iwork, int *ifail, int *info) {
    const int nn = *n;
    const int want_vectors = fb_sspgvx_wants_vectors(*jobz);
    int full_lda = (nn > 0) ? nn : 1;
    int full_lwork = (nn > 0) ? ((nn * nn) + (2 * nn) + 1) : 1;
    float *full_a;
    float *full_b;
    float *full_work;

    (void)work;

    *info = 0;
    *m = 0;

    if (*itype < 1 || *itype > 3) {
        *info = -1;
        return;
    }
    if (!fb_sspgvx_valid_jobz(*jobz)) {
        *info = -2;
        return;
    }
    if (!fb_sspgvx_valid_range(*range)) {
        *info = -3;
        return;
    }
    if (!fb_sspgvx_valid_uplo(*uplo)) {
        *info = -4;
        return;
    }
    if (nn < 0) {
        *info = -5;
        return;
    }
    if (want_vectors && *ldz < ((nn > 0) ? nn : 1)) {
        *info = -16;
        return;
    }
    if (!want_vectors && *ldz < 1) {
        *info = -16;
        return;
    }
    if ((*range == 'V' || *range == 'v') && nn > 0 && *vu <= *vl) {
        *info = -9;
        return;
    }
    if ((*range == 'I' || *range == 'i') && nn > 0) {
        if (*il < 1 || *il > nn) {
            *info = -10;
            return;
        }
        if (*iu < *il || *iu > nn) {
            *info = -11;
            return;
        }
    }
    if (nn == 0) {
        return;
    }

    full_a = (float *)calloc((size_t)full_lda * (size_t)nn, sizeof(float));
    full_b = (float *)calloc((size_t)full_lda * (size_t)nn, sizeof(float));
    full_work = (float *)calloc((size_t)full_lwork, sizeof(float));
    if (full_a == NULL || full_b == NULL || full_work == NULL) {
        free(full_a);
        free(full_b);
        free(full_work);
        *info = -20;
        return;
    }

    if (*uplo == 'U' || *uplo == 'u') {
        fb_sspgvx_unpack_upper(full_a, full_lda, ap, nn);
        fb_sspgvx_unpack_upper(full_b, full_lda, bp, nn);
    } else {
        fb_sspgvx_unpack_lower(full_a, full_lda, ap, nn);
        fb_sspgvx_unpack_lower(full_b, full_lda, bp, nn);
    }

    ssygvx_(itype, jobz, range, uplo, n, full_a, &full_lda, full_b, &full_lda, vl, vu, il, iu, abstol, m, w, z, ldz,
            full_work, &full_lwork, iwork, ifail, info);

    free(full_a);
    free(full_b);
    free(full_work);
}
