#include <blas_reference.h>
#include <stdint.h>


#include <stdlib.h>

extern void zhegvd_(int *itype, const char *jobz, const char *uplo, int *n, double _Complex *a, int *lda,
                    double _Complex *b, int *ldb, double *w, double _Complex *work, int *lwork, double *rwork,
                    int *lrwork, int *iwork, int *liwork, int *info);

static int fb_zhpgvd_wants_vectors(char jobz) {
    return jobz == 'V' || jobz == 'v';
}

static int fb_zhpgvd_valid_jobz(char jobz) {
    return jobz == 'N' || jobz == 'n' || jobz == 'V' || jobz == 'v';
}

static int fb_zhpgvd_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static double _Complex fb_zhpgvd_conjugate(double _Complex value) {
    return (__real__ value) - ((__imag__ value) * _Complex_I);
}

static void fb_zhpgvd_unpack_upper(double _Complex *dst, int lda, const double _Complex *ap, int n) {
    int packed_index = 0;
    int column;

    for (column = 0; column < n; column++) {
        int row;

        for (row = 0; row <= column; row++) {
            const double _Complex value = ap[packed_index++];

            dst[row + (column * lda)] = value;
            dst[column + (row * lda)] = (row == column) ? value : fb_zhpgvd_conjugate(value);
        }
    }
}

static void fb_zhpgvd_unpack_lower(double _Complex *dst, int lda, const double _Complex *ap, int n) {
    int packed_index = 0;
    int column;

    for (column = 0; column < n; column++) {
        int row;

        for (row = column; row < n; row++) {
            const double _Complex value = ap[packed_index++];

            dst[row + (column * lda)] = value;
            dst[column + (row * lda)] = (row == column) ? value : fb_zhpgvd_conjugate(value);
        }
    }
}

LAPACK_AUX FBR_EXPORT void zhpgvd_(int *itype, char *jobz, char *uplo, int *n, double _Complex *ap, double _Complex *bp,
                                   double *w, double _Complex *z, int *ldz, double _Complex *work, int *lwork,
                                   double *rwork, int *lrwork, int *iwork, int *liwork, int *info) {
    const int nn = *n;
    const int want_vectors = fb_zhpgvd_wants_vectors(*jobz);
    int full_lwork = 1;
    int full_lrwork = (nn > 0) ? (3 * nn) : 1;
    int full_liwork = 1;
    int full_lda = (nn > 0) ? nn : 1;
    int full_iwork = 0;
    const int workspace_query = (*lwork == -1) || (*lrwork == -1) || (*liwork == -1);
    char dense_jobz;
    char dense_uplo;
    double _Complex query_work[1] = {0};
    double _Complex query_a[1] = {0};
    double _Complex query_b[1] = {0};
    double query_w[1] = {0.0};
    double query_rwork[1] = {0.0};
    int query_lwork = -1;
    int query_lrwork = -1;
    int query_iwork[1] = {0};
    int query_liwork = -1;
    int query_lda = 1;
    int query_info = 0;
    double _Complex *full_a;
    double _Complex *full_b;
    double _Complex *full_work;
    double *full_rwork;

    *info = 0;

    if (*itype < 1 || *itype > 3) {
        *info = -1;
        return;
    }
    if (!fb_zhpgvd_valid_jobz(*jobz)) {
        *info = -2;
        return;
    }
    if (!fb_zhpgvd_valid_uplo(*uplo)) {
        *info = -3;
        return;
    }
    if (nn < 0) {
        *info = -4;
        return;
    }
    if (nn > 0) {
        zhegvd_(itype, jobz, uplo, n, query_a, &query_lda, query_b, &query_lda, query_w, query_work, &query_lwork,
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
        work[0] = (double)full_lwork;
        rwork[0] = (double)full_lrwork;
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

    full_a = (double _Complex *)calloc((size_t)full_lda * (size_t)nn, sizeof(double _Complex));
    full_b = (double _Complex *)calloc((size_t)full_lda * (size_t)nn, sizeof(double _Complex));
    full_work = (double _Complex *)calloc((size_t)full_lwork, sizeof(double _Complex));
    full_rwork = (double *)calloc((size_t)full_lrwork, sizeof(double));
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
        fb_zhpgvd_unpack_upper(full_a, full_lda, ap, nn);
        fb_zhpgvd_unpack_upper(full_b, full_lda, bp, nn);
    } else {
        fb_zhpgvd_unpack_lower(full_a, full_lda, ap, nn);
        fb_zhpgvd_unpack_lower(full_b, full_lda, bp, nn);
    }

    zhegvd_(itype, &dense_jobz, &dense_uplo, n, full_a, &full_lda, full_b, &full_lda, w, full_work, &full_lwork,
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
