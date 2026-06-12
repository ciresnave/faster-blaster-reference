#include <blas_reference.h>
#include <stdint.h>


#include <stdlib.h>

extern void ssygvd_(int *itype, const char *jobz, const char *uplo, int *n, float *a, int *lda, float *b, int *ldb,
                    float *w, float *work, int *lwork, int *iwork, int *liwork, int *info);

static int fb_sspgvd_wants_vectors(char jobz) {
    return jobz == 'V' || jobz == 'v';
}

static int fb_sspgvd_valid_jobz(char jobz) {
    return jobz == 'N' || jobz == 'n' || jobz == 'V' || jobz == 'v';
}

static int fb_sspgvd_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static void fb_sspgvd_unpack_upper(float *dst, int lda, const float *ap, int n) {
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

static void fb_sspgvd_unpack_lower(float *dst, int lda, const float *ap, int n) {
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

LAPACK_AUX FBR_EXPORT void sspgvd_(int *itype, char *jobz, char *uplo, int *n, float *ap, float *bp, float *w, float *z,
                                   int *ldz, float *work, int *lwork, int *iwork, int *liwork, int *info) {
    const int nn = *n;
    const int want_vectors = fb_sspgvd_wants_vectors(*jobz);
    int full_lwork = (nn > 0) ? (3 * nn) : 1;
    int full_liwork = 1;
    int full_lda = (nn > 0) ? nn : 1;
    int full_iwork = 0;
    const int workspace_query = (*lwork == -1) || (*liwork == -1);
    char dense_jobz;
    char dense_uplo;
    float *full_a;
    float *full_b;
    float *full_work;

    *info = 0;

    if (*itype < 1 || *itype > 3) {
        *info = -1;
        return;
    }
    if (!fb_sspgvd_valid_jobz(*jobz)) {
        *info = -2;
        return;
    }
    if (!fb_sspgvd_valid_uplo(*uplo)) {
        *info = -3;
        return;
    }
    if (nn < 0) {
        *info = -4;
        return;
    }
    if (want_vectors && *ldz < ((nn > 0) ? nn : 1)) {
        *info = -9;
        return;
    }
    if (!want_vectors && *ldz < 1) {
        *info = -9;
        return;
    }
    if (workspace_query) {
        work[0] = (float)full_lwork;
        iwork[0] = full_liwork;
        return;
    }
    if (*lwork < full_lwork) {
        *info = -11;
        return;
    }
    if (*liwork < full_liwork) {
        *info = -13;
        return;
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

    dense_jobz = *jobz;
    if (dense_jobz == 'v') {
        dense_jobz = 'V';
    } else if (dense_jobz == 'n') {
        dense_jobz = 'N';
    }

    dense_uplo = *uplo;
    if (dense_uplo == 'u') {
        dense_uplo = 'U';
    } else if (dense_uplo == 'l') {
        dense_uplo = 'L';
    }

    if (dense_uplo == 'U') {
        fb_sspgvd_unpack_upper(full_a, full_lda, ap, nn);
        fb_sspgvd_unpack_upper(full_b, full_lda, bp, nn);
    } else {
        fb_sspgvd_unpack_lower(full_a, full_lda, ap, nn);
        fb_sspgvd_unpack_lower(full_b, full_lda, bp, nn);
    }

    ssygvd_(itype, &dense_jobz, &dense_uplo, n, full_a, &full_lda, full_b, &full_lda, w, full_work, &full_lwork,
            &full_iwork, &full_liwork, info);

    if (*info == 0 && want_vectors) {
        int column;

        for (column = 0; column < nn; column++) {
            int row;

            for (row = 0; row < nn; row++) {
                z[row + (column * (*ldz))] = full_a[row + (column * full_lda)];
            }
        }
    }

    free(full_a);
    free(full_b);
    free(full_work);
}
