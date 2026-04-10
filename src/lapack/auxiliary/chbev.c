#include <blas_reference.h>
#include <stdlib.h>

extern void chpev_(char *jobz, char *uplo, int *n, float _Complex *ap, float *w, float _Complex *z, int *ldz,
                   float _Complex *work, float *rwork, int *info);

static int fb_chbev_wants_vectors(char jobz) {
    return jobz == 'V' || jobz == 'v';
}

static int fb_chbev_valid_jobz(char jobz) {
    return jobz == 'N' || jobz == 'n' || jobz == 'V' || jobz == 'v';
}

static int fb_chbev_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static void fb_chbev_band_to_packed_upper(float _Complex *ap, const float _Complex *ab, int ldab, int n, int kd) {
    int index = 0;
    int col;

    for (col = 0; col < n; col++) {
        int row;

        for (row = 0; row <= col; row++) {
            float _Complex value = 0.0F + (0.0F * _Complex_I);

            if ((col - row) <= kd) {
                value = ab[(kd + row - col) + (col * ldab)];
            }
            ap[index++] = value;
        }
    }
}

static void fb_chbev_band_to_packed_lower(float _Complex *ap, const float _Complex *ab, int ldab, int n, int kd) {
    int index = 0;
    int col;

    for (col = 0; col < n; col++) {
        int row;

        for (row = col; row < n; row++) {
            float _Complex value = 0.0F + (0.0F * _Complex_I);

            if ((row - col) <= kd) {
                value = ab[(row - col) + (col * ldab)];
            }
            ap[index++] = value;
        }
    }
}

LAPACK_AUX FBR_EXPORT void chbev_(char *jobz, char *uplo, int *n, int *kd, float _Complex *ab, int *ldab, float *w,
                                  float _Complex *z, int *ldz, float _Complex *work, float *rwork, int *info) {
    const int nn = *n;
    const int want_vectors = fb_chbev_wants_vectors(*jobz);
    const int min_ldz = want_vectors ? ((nn > 1) ? nn : 1) : 1;
    const size_t packed_count = ((size_t)nn * (size_t)(nn + 1)) / 2;
    float _Complex *ap = NULL;

    (void)work;
    (void)rwork;
    *info = 0;

    if (!fb_chbev_valid_jobz(*jobz)) {
        *info = -1;
        return;
    }
    if (!fb_chbev_valid_uplo(*uplo)) {
        *info = -2;
        return;
    }
    if (nn < 0) {
        *info = -3;
        return;
    }
    if (*kd < 0) {
        *info = -4;
        return;
    }
    if (*ldab < (*kd + 1)) {
        *info = -6;
        return;
    }
    if (*ldz < min_ldz) {
        *info = -9;
        return;
    }
    if (nn == 0) {
        return;
    }

    ap = (float _Complex *)malloc(sizeof(float _Complex) * packed_count);
    if (ap == NULL) {
        *info = -100;
        return;
    }

    if (*uplo == 'U' || *uplo == 'u') {
        fb_chbev_band_to_packed_upper(ap, ab, *ldab, nn, *kd);
    } else {
        fb_chbev_band_to_packed_lower(ap, ab, *ldab, nn, *kd);
    }

    chpev_(jobz, uplo, n, ap, w, z, ldz, work, rwork, info);
    free(ap);
}
