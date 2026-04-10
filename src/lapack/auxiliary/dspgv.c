#include <blas_reference.h>

#include <stdlib.h>

extern int dsygv_ref(int itype, char jobz, char uplo, int n, double *a, int lda, double *b, int ldb, double *w,
                     double *work, int lwork, int *info);

static int fb_dspgv_wants_vectors(char jobz) {
    return jobz == 'V' || jobz == 'v';
}

static int fb_dspgv_valid_jobz(char jobz) {
    return jobz == 'N' || jobz == 'n' || jobz == 'V' || jobz == 'v';
}

static int fb_dspgv_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static void fb_dspgv_unpack_upper(double *dst, int lda, const double *ap, int n) {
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

static void fb_dspgv_unpack_lower(double *dst, int lda, const double *ap, int n) {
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

LAPACK_AUX FBR_EXPORT void dspgv_(int *itype, char *jobz, char *uplo, int *n, double *ap, double *bp, double *w,
                                  double *z, int *ldz, double *work, int *info) {
    const int nn = *n;
    const int want_vectors = fb_dspgv_wants_vectors(*jobz);
    const int full_lda = (nn > 0) ? nn : 1;
    const int full_lwork = (nn > 0) ? ((nn * nn) + (2 * nn)) : 1;
    double *full_a;
    double *full_b;
    double *full_work;

    (void)work;

    *info = 0;

    if (*itype < 1 || *itype > 3) {
        *info = -1;
        return;
    }
    if (!fb_dspgv_valid_jobz(*jobz)) {
        *info = -2;
        return;
    }
    if (!fb_dspgv_valid_uplo(*uplo)) {
        *info = -3;
        return;
    }
    if (nn < 0) {
        *info = -4;
        return;
    }
    if (*ldz < 1 || (want_vectors && *ldz < nn)) {
        *info = -9;
        return;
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
        *info = -10;
        return;
    }

    if (*uplo == 'U' || *uplo == 'u') {
        fb_dspgv_unpack_upper(full_a, full_lda, ap, nn);
        fb_dspgv_unpack_upper(full_b, full_lda, bp, nn);
    } else {
        fb_dspgv_unpack_lower(full_a, full_lda, ap, nn);
        fb_dspgv_unpack_lower(full_b, full_lda, bp, nn);
    }

    dsygv_ref(*itype, *jobz, *uplo, nn, full_a, full_lda, full_b, full_lda, w, full_work, full_lwork, info);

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
