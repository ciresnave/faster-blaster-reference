#include <blas_reference.h>

#include <stdlib.h>

extern void zhegvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, double _Complex *a,
                    int *lda, double _Complex *b, int *ldb, double *vl, double *vu, int *il, int *iu, double *abstol,
                    int *m, double *w, double _Complex *z, int *ldz, double _Complex *work, int *lwork, double *rwork,
                    int *iwork, int *ifail, int *info);

static int fb_zhpgvx_wants_vectors(char jobz) {
    return jobz == 'V' || jobz == 'v';
}

static int fb_zhpgvx_valid_jobz(char jobz) {
    return jobz == 'N' || jobz == 'n' || jobz == 'V' || jobz == 'v';
}

static int fb_zhpgvx_valid_range(char range) {
    return range == 'A' || range == 'a' || range == 'V' || range == 'v' || range == 'I' || range == 'i';
}

static int fb_zhpgvx_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static double _Complex fb_zhpgvx_conjugate(double _Complex value) {
    return (__real__ value) - ((__imag__ value) * _Complex_I);
}

static void fb_zhpgvx_unpack_upper(double _Complex *dst, int lda, const double _Complex *ap, int n) {
    int packed_index = 0;
    int column;

    for (column = 0; column < n; column++) {
        int row;

        for (row = 0; row <= column; row++) {
            const double _Complex value = ap[packed_index++];

            dst[row + (column * lda)] = value;
            dst[column + (row * lda)] = (row == column) ? value : fb_zhpgvx_conjugate(value);
        }
    }
}

static void fb_zhpgvx_unpack_lower(double _Complex *dst, int lda, const double _Complex *ap, int n) {
    int packed_index = 0;
    int column;

    for (column = 0; column < n; column++) {
        int row;

        for (row = column; row < n; row++) {
            const double _Complex value = ap[packed_index++];

            dst[row + (column * lda)] = value;
            dst[column + (row * lda)] = (row == column) ? value : fb_zhpgvx_conjugate(value);
        }
    }
}

LAPACK_AUX FBR_EXPORT void zhpgvx_(int *itype, char *jobz, char *range, char *uplo, int *n, double _Complex *ap,
                                   double _Complex *bp, double *vl, double *vu, int *il, int *iu, double *abstol,
                                   int *m, double *w, double _Complex *z, int *ldz, double _Complex *work,
                                   double *rwork, int *iwork, int *ifail, int *info) {
    const int nn = *n;
    const int want_vectors = fb_zhpgvx_wants_vectors(*jobz);
    int full_lda = (nn > 0) ? nn : 1;
    int full_lwork = (nn > 0) ? (8 * nn) : 1;
    const int full_lrwork = (nn > 0) ? (3 * nn) : 1;
    double _Complex *full_a;
    double _Complex *full_b;
    double _Complex *full_work;
    double *full_rwork;

    (void)work;
    (void)rwork;

    *info = 0;
    *m = 0;

    if (*itype < 1 || *itype > 3) {
        *info = -1;
        return;
    }
    if (!fb_zhpgvx_valid_jobz(*jobz)) {
        *info = -2;
        return;
    }
    if (!fb_zhpgvx_valid_range(*range)) {
        *info = -3;
        return;
    }
    if (!fb_zhpgvx_valid_uplo(*uplo)) {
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

    if (*uplo == 'U' || *uplo == 'u') {
        fb_zhpgvx_unpack_upper(full_a, full_lda, ap, nn);
        fb_zhpgvx_unpack_upper(full_b, full_lda, bp, nn);
    } else {
        fb_zhpgvx_unpack_lower(full_a, full_lda, ap, nn);
        fb_zhpgvx_unpack_lower(full_b, full_lda, bp, nn);
    }

    zhegvx_(itype, jobz, range, uplo, n, full_a, &full_lda, full_b, &full_lda, vl, vu, il, iu, abstol, m, w, z, ldz,
            full_work, &full_lwork, full_rwork, iwork, ifail, info);

    free(full_a);
    free(full_b);
    free(full_work);
    free(full_rwork);
}
