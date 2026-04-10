#include <blas_reference.h>
#include <stdlib.h>

extern void zheevd_(const char *jobz, const char *uplo, int *n, double _Complex *a, int *lda, double *w,
                    double _Complex *work, int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork, int *info);

static int fb_zhpevd_wants_vectors(char jobz) {
    return jobz == 'V' || jobz == 'v';
}

static int fb_zhpevd_valid_jobz(char jobz) {
    return jobz == 'N' || jobz == 'n' || jobz == 'V' || jobz == 'v';
}

static int fb_zhpevd_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static int fb_zhpevd_min_lwork(int n, int want_vectors) {
    if (n <= 1) {
        return 1;
    }
    return want_vectors ? ((2 * n) + (n * n)) : (n + 1);
}

static int fb_zhpevd_min_lrwork(int n, int want_vectors) {
    if (n <= 1) {
        return 1;
    }
    return want_vectors ? (1 + (5 * n) + (2 * n * n)) : n;
}

static int fb_zhpevd_min_liwork(int n, int want_vectors) {
    if (n <= 1) {
        return 1;
    }
    return want_vectors ? (3 + (5 * n)) : 1;
}

static void fb_zhpevd_unpack_upper(double _Complex *dst, int lda, const double _Complex *ap, int n) {
    int index = 0;
    int col;
    for (col = 0; col < n; col++) {
        int row;
        for (row = 0; row <= col; row++) {
            const double _Complex value = ap[index++];
            dst[row + (col * lda)] = value;
            dst[col + (row * lda)] = (row == col) ? value : conj(value);
        }
    }
}

static void fb_zhpevd_unpack_lower(double _Complex *dst, int lda, const double _Complex *ap, int n) {
    int index = 0;
    int col;
    for (col = 0; col < n; col++) {
        int row;
        for (row = col; row < n; row++) {
            const double _Complex value = ap[index++];
            dst[row + (col * lda)] = value;
            dst[col + (row * lda)] = (row == col) ? value : conj(value);
        }
    }
}

LAPACK_AUX FBR_EXPORT void zhpevd_(char *jobz, char *uplo, int *n, double _Complex *ap, double *w, double _Complex *z,
                                   int *ldz, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *iwork,
                                   int *liwork, int *info) {
    const int nn = *n;
    const int want_vectors = fb_zhpevd_wants_vectors(*jobz);
    const int min_dim = (nn > 1) ? nn : 1;
    const int min_ldz = want_vectors ? min_dim : 1;
    int full_lwork = fb_zhpevd_min_lwork(nn, want_vectors);
    int full_lrwork = fb_zhpevd_min_lrwork(nn, want_vectors);
    int full_liwork = fb_zhpevd_min_liwork(nn, want_vectors);
    int query_lwork = -1;
    int query_lrwork = -1;
    int query_liwork = -1;
    int full_lda = min_dim;
    double _Complex work_query[1] = {0};
    double rwork_query[1] = {0};
    int iwork_query[1] = {0};
    double _Complex *full_a = NULL;
    double _Complex *full_work = NULL;
    double *full_rwork = NULL;
    int *full_iwork = NULL;

    *info = 0;
    if (!fb_zhpevd_valid_jobz(*jobz)) {
        *info = -1;
        return;
    }
    if (!fb_zhpevd_valid_uplo(*uplo)) {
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

    zheevd_(jobz, uplo, n, z, &full_lda, w, work_query, &query_lwork, rwork_query, &query_lrwork, iwork_query,
            &query_liwork, info);
    if (*info == 0) {
        if ((__real__ work_query[0]) > (double)full_lwork) {
            full_lwork = (int)(__real__ work_query[0]);
        }
        if (rwork_query[0] > (double)full_lrwork) {
            full_lrwork = (int)rwork_query[0];
        }
        if (iwork_query[0] > full_liwork) {
            full_liwork = iwork_query[0];
        }
    }
    *info = 0;

    if (work != NULL) {
        work[0] = (double)full_lwork + (0.0 * _Complex_I);
    }
    if (rwork != NULL) {
        rwork[0] = (double)full_lrwork;
    }
    if (iwork != NULL) {
        iwork[0] = full_liwork;
    }
    if (*lwork == -1 || *lrwork == -1 || *liwork == -1) {
        return;
    }
    if (*lwork < full_lwork) {
        *info = -9;
        return;
    }
    if (*lrwork < full_lrwork) {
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
    if (nn == 1) {
        w[0] = __real__ ap[0];
        if (want_vectors) {
            z[0] = 1.0 + (0.0 * _Complex_I);
        }
        return;
    }

    full_a = (double _Complex *)calloc((size_t)full_lda * (size_t)nn, sizeof(double _Complex));
    full_work = (double _Complex *)malloc(sizeof(double _Complex) * full_lwork);
    full_rwork = (double *)malloc(sizeof(double) * full_lrwork);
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
        fb_zhpevd_unpack_upper(full_a, full_lda, ap, nn);
    } else {
        fb_zhpevd_unpack_lower(full_a, full_lda, ap, nn);
    }

    zheevd_(jobz, uplo, n, full_a, &full_lda, w, full_work, &full_lwork, full_rwork, &full_lrwork, full_iwork,
            &full_liwork, info);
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
