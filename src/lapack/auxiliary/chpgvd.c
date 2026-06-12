#include <blas_reference.h>
#include <stdint.h>


#include <stdlib.h>

extern void chegvd_(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda,
                    float _Complex *b, int *ldb, float *w, float _Complex *work, int *lwork, float *rwork, int *lrwork,
                    int *iwork, int *liwork, int *info);

static int fb_chpgvd_wants_vectors(char jobz) {
    return jobz == 'V' || jobz == 'v';
}

static int fb_chpgvd_valid_jobz(char jobz) {
    return jobz == 'N' || jobz == 'n' || jobz == 'V' || jobz == 'v';
}

static int fb_chpgvd_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static float _Complex fb_chpgvd_conjugate(float _Complex value) {
    return (__real__ value) - ((__imag__ value) * _Complex_I);
}

static void fb_chpgvd_unpack_upper(float _Complex *dst, int lda, const float _Complex *ap, int n) {
    int packed_index = 0;
    int column;

    for (column = 0; column < n; column++) {
        int row;

        for (row = 0; row <= column; row++) {
            const float _Complex value = ap[packed_index++];

            dst[row + (column * lda)] = value;
            dst[column + (row * lda)] = (row == column) ? value : fb_chpgvd_conjugate(value);
        }
    }
}

static void fb_chpgvd_unpack_lower(float _Complex *dst, int lda, const float _Complex *ap, int n) {
    int packed_index = 0;
    int column;

    for (column = 0; column < n; column++) {
        int row;

        for (row = column; row < n; row++) {
            const float _Complex value = ap[packed_index++];

            dst[row + (column * lda)] = value;
            dst[column + (row * lda)] = (row == column) ? value : fb_chpgvd_conjugate(value);
        }
    }
}

LAPACK_AUX FBR_EXPORT void chpgvd_(int *itype, char *jobz, char *uplo, int *n, float _Complex *ap, float _Complex *bp,
                                   float *w, float _Complex *z, int *ldz, float _Complex *work, int *lwork,
                                   float *rwork, int *lrwork, int *iwork, int *liwork, int *info) {
    const int nn = *n;
    const int want_vectors = fb_chpgvd_wants_vectors(*jobz);
    int full_lwork = 1;
    int full_lrwork = (nn > 0) ? (3 * nn) : 1;
    int full_liwork = 1;
    int full_lda = (nn > 0) ? nn : 1;
    int full_iwork = 0;
    const int workspace_query = (*lwork == -1) || (*lrwork == -1) || (*liwork == -1);
    char dense_jobz;
    char dense_uplo;
    float _Complex query_work[1] = {0};
    float _Complex query_a[1] = {0};
    float _Complex query_b[1] = {0};
    float query_w[1] = {0.0F};
    float query_rwork[1] = {0.0F};
    int query_lwork = -1;
    int query_lrwork = -1;
    int query_iwork[1] = {0};
    int query_liwork = -1;
    int query_lda = 1;
    int query_info = 0;
    float _Complex *full_a;
    float _Complex *full_b;
    float _Complex *full_work;
    float *full_rwork;

    *info = 0;

    if (*itype < 1 || *itype > 3) {
        *info = -1;
        return;
    }
    if (!fb_chpgvd_valid_jobz(*jobz)) {
        *info = -2;
        return;
    }
    if (!fb_chpgvd_valid_uplo(*uplo)) {
        *info = -3;
        return;
    }
    if (nn < 0) {
        *info = -4;
        return;
    }
    if (nn > 0) {
        chegvd_(itype, jobz, uplo, n, query_a, &query_lda, query_b, &query_lda, query_w, query_work, &query_lwork,
                query_rwork, &query_lrwork, query_iwork, &query_liwork, &query_info);
        full_lwork = (int)__real__ query_work[0];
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
        rwork[0] = (float)full_lrwork;
        iwork[0] = full_liwork;
        return;
    }
    if (*lwork < full_lwork) {
        *info = -11;
        return;
    }
    if (*lrwork < full_lrwork) {
        *info = -13;
        return;
    }
    if (*liwork < full_liwork) {
        *info = -15;
        return;
    }
    if (nn == 0) {
        return;
    }

    full_a = (float _Complex *)calloc((size_t)full_lda * (size_t)nn, sizeof(float _Complex));
    full_b = (float _Complex *)calloc((size_t)full_lda * (size_t)nn, sizeof(float _Complex));
    full_work = (float _Complex *)calloc((size_t)full_lwork, sizeof(float _Complex));
    full_rwork = (float *)calloc((size_t)full_lrwork, sizeof(float));
    if (full_a == NULL || full_b == NULL || full_work == NULL || full_rwork == NULL) {
        free(full_a);
        free(full_b);
        free(full_work);
        free(full_rwork);
        *info = -21;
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
        fb_chpgvd_unpack_upper(full_a, full_lda, ap, nn);
        fb_chpgvd_unpack_upper(full_b, full_lda, bp, nn);
    } else {
        fb_chpgvd_unpack_lower(full_a, full_lda, ap, nn);
        fb_chpgvd_unpack_lower(full_b, full_lda, bp, nn);
    }

    chegvd_(itype, &dense_jobz, &dense_uplo, n, full_a, &full_lda, full_b, &full_lda, w, full_work, &full_lwork,
            full_rwork, &full_lrwork, &full_iwork, &full_liwork, info);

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
    free(full_rwork);
}
