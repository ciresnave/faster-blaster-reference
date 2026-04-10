#include <blas_reference.h>

#include <stdlib.h>

extern void dsygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, double *a, int *lda,
                    double *b, int *ldb, double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w,
                    double *z, int *ldz, double *work, int *lwork, int *iwork, int *ifail, int *info);

static int fb_dspgvx_wants_vectors(char jobz) {
    return jobz == 'V' || jobz == 'v';
}

static int fb_dspgvx_valid_jobz(char jobz) {
    return jobz == 'N' || jobz == 'n' || jobz == 'V' || jobz == 'v';
}

static int fb_dspgvx_valid_range(char range) {
    return range == 'A' || range == 'a' || range == 'V' || range == 'v' || range == 'I' || range == 'i';
}

static int fb_dspgvx_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static void fb_dspgvx_unpack_upper(double *dst, int lda, const double *ap, int n) {
    int packed_index = 0;
    int column;

    for (column = 0; column < n; column++) {
        int row;

        for (row = 0; row <= column; row++) {
            const double value = ap[packed_index++];

            dst[row + (column * lda)] = value;
            dst[column + (row * lda)] = value;
        }
    }
}

static void fb_dspgvx_unpack_lower(double *dst, int lda, const double *ap, int n) {
    int packed_index = 0;
    int column;

    for (column = 0; column < n; column++) {
        int row;

        for (row = column; row < n; row++) {
            const double value = ap[packed_index++];

            dst[row + (column * lda)] = value;
            dst[column + (row * lda)] = value;
        }
    }
}

LAPACK_AUX FBR_EXPORT void dspgvx_(int *itype, char *jobz, char *range, char *uplo, int *n, double *ap, double *bp,
                                   double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w,
                                   double *z, int *ldz, double *work, int *iwork, int *ifail, int *info) {
    const int nn = *n;
    const int want_vectors = fb_dspgvx_wants_vectors(*jobz);
    int full_lda = (nn > 0) ? nn : 1;
    int full_lwork = (nn > 0) ? ((nn * nn) + (2 * nn) + 1) : 1;
    double *full_a;
    double *full_b;
    double *full_work;

    (void)work;

    *info = 0;
    *m = 0;

    if (*itype < 1 || *itype > 3) {
        *info = -1;
        return;
    }
    if (!fb_dspgvx_valid_jobz(*jobz)) {
        *info = -2;
        return;
    }
    if (!fb_dspgvx_valid_range(*range)) {
        *info = -3;
        return;
    }
    if (!fb_dspgvx_valid_uplo(*uplo)) {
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

    full_a = (double *)calloc((size_t)full_lda * (size_t)nn, sizeof(double));
    full_b = (double *)calloc((size_t)full_lda * (size_t)nn, sizeof(double));
    full_work = (double *)calloc((size_t)full_lwork, sizeof(double));
    if (full_a == NULL || full_b == NULL || full_work == NULL) {
        free(full_a);
        free(full_b);
        free(full_work);
        *info = -20;
        return;
    }

    if (*uplo == 'U' || *uplo == 'u') {
        fb_dspgvx_unpack_upper(full_a, full_lda, ap, nn);
        fb_dspgvx_unpack_upper(full_b, full_lda, bp, nn);
    } else {
        fb_dspgvx_unpack_lower(full_a, full_lda, ap, nn);
        fb_dspgvx_unpack_lower(full_b, full_lda, bp, nn);
    }

    dsygvx_(itype, jobz, range, uplo, n, full_a, &full_lda, full_b, &full_lda, vl, vu, il, iu, abstol, m, w, z, ldz,
            full_work, &full_lwork, iwork, ifail, info);

    free(full_a);
    free(full_b);
    free(full_work);
}
