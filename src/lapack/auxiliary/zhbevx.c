#include <blas_reference.h>
#include <stdint.h>
#include <stdlib.h>


extern void zhpevx_(char *jobz, char *range, char *uplo, int *n, double _Complex *ap, double *vl, double *vu, int *il,
                    int *iu, double *abstol, int *m, double *w, double _Complex *z, int *ldz, double _Complex *work,
                    double *rwork, int *iwork, int *ifail, int *info);

static int fb_zhbevx_wants_vectors(char jobz) {
    return jobz == 'V' || jobz == 'v';
}

static int fb_zhbevx_valid_jobz(char jobz) {
    return jobz == 'N' || jobz == 'n' || jobz == 'V' || jobz == 'v';
}

static int fb_zhbevx_valid_range(char range) {
    return range == 'A' || range == 'a' || range == 'V' || range == 'v' || range == 'I' || range == 'i';
}

static int fb_zhbevx_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static void fb_zhbevx_band_to_packed_upper(double _Complex *ap, const double _Complex *ab, int ldab, int n, int kd) {
    int index = 0;
    int col;

    for (col = 0; col < n; col++) {
        int row;

        for (row = 0; row <= col; row++) {
            double _Complex value = 0.0 + (0.0 * _Complex_I);

            if ((col - row) <= kd) {
                value = ab[(kd + row - col) + (col * ldab)];
            }
            ap[index++] = value;
        }
    }
}

static void fb_zhbevx_band_to_packed_lower(double _Complex *ap, const double _Complex *ab, int ldab, int n, int kd) {
    int index = 0;
    int col;

    for (col = 0; col < n; col++) {
        int row;

        for (row = col; row < n; row++) {
            double _Complex value = 0.0 + (0.0 * _Complex_I);

            if ((row - col) <= kd) {
                value = ab[(row - col) + (col * ldab)];
            }
            ap[index++] = value;
        }
    }
}

LAPACK_AUX FBR_EXPORT void zhbevx_(char *jobz, char *range, char *uplo, int *n, int *kd, double _Complex *ab, int *ldab,
                                   double _Complex *q, int *ldq, double *vl, double *vu, int *il, int *iu,
                                   double *abstol, int *m, double *w, double _Complex *z, int *ldz,
                                   double _Complex *work, double *rwork, int *iwork, int *ifail, int *info) {
    const int nn = *n;
    const int want_vectors = fb_zhbevx_wants_vectors(*jobz);
    const int min_dim = (nn > 1) ? nn : 1;
    const int min_ldq = want_vectors ? min_dim : 1;
    const int min_ldz = want_vectors ? min_dim : 1;
    const size_t packed_count = ((size_t)nn * (size_t)(nn + 1)) / 2;
    double _Complex *ap = NULL;

    (void)q;
    *info = 0;
    *m = 0;

    if (!fb_zhbevx_valid_jobz(*jobz)) {
        *info = -1;
        return;
    }
    if (!fb_zhbevx_valid_range(*range)) {
        *info = -2;
        return;
    }
    if (!fb_zhbevx_valid_uplo(*uplo)) {
        *info = -3;
        return;
    }
    if (nn < 0) {
        *info = -4;
        return;
    }
    if (*kd < 0) {
        *info = -5;
        return;
    }
    if (*ldab < (*kd + 1)) {
        *info = -7;
        return;
    }
    if (want_vectors && *ldq < min_ldq) {
        *info = -9;
        return;
    }
    if ((*range == 'V' || *range == 'v') && nn > 0 && *vu <= *vl) {
        *info = -11;
        return;
    }
    if ((*range == 'I' || *range == 'i') && nn > 0) {
        if (*il < 1 || *il > nn) {
            *info = -12;
            return;
        }
        if (*iu < *il || *iu > nn) {
            *info = -13;
            return;
        }
    }
    if (*ldz < min_ldz) {
        *info = -18;
        return;
    }
    if (nn == 0) {
        return;
    }

    ap = (double _Complex *)malloc(sizeof(double _Complex) * packed_count);
    if (ap == NULL) {
        *info = -100;
        return;
    }

    if (*uplo == 'U' || *uplo == 'u') {
        fb_zhbevx_band_to_packed_upper(ap, ab, *ldab, nn, *kd);
    } else {
        fb_zhbevx_band_to_packed_lower(ap, ab, *ldab, nn, *kd);
    }

    zhpevx_(jobz, range, uplo, n, ap, vl, vu, il, iu, abstol, m, w, z, ldz, work, rwork, iwork, ifail, info);
    free(ap);
}
