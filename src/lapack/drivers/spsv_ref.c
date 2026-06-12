#include <fbr_export.h>

extern void ssptrf_(char *uplo, int *n, float *ap, int *ipiv, int *info);
extern void ssptrs_(char *uplo, int *n, int *nrhs, float *ap, int *ipiv, float *b, int *ldb, int *info);
extern void dsptrf_(char *uplo, int *n, double *ap, int *ipiv, int *info);
extern void dsptrs_(char *uplo, int *n, int *nrhs, double *ap, int *ipiv, double *b, int *ldb, int *info);

static int fb_spsv_is_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

FBR_EXPORT void sspsv_(char *uplo, int *n, int *nrhs, float *ap, int *ipiv, float *b, int *ldb, int *info) {
    *info = 0;

    if (uplo == 0 || !fb_spsv_is_valid_uplo(*uplo)) {
        *info = -1;
        return;
    }
    if (*n < 0) {
        *info = -2;
        return;
    }
    if (*nrhs < 0) {
        *info = -3;
        return;
    }
    if (*ldb < ((*n > 0) ? *n : 1)) {
        *info = -7;
        return;
    }
    if (*n == 0 || *nrhs == 0) {
        return;
    }

    ssptrf_(uplo, n, ap, ipiv, info);
    if (*info == 0) {
        ssptrs_(uplo, n, nrhs, ap, ipiv, b, ldb, info);
    }
}

FBR_EXPORT void dspsv_(char *uplo, int *n, int *nrhs, double *ap, int *ipiv, double *b, int *ldb, int *info) {
    *info = 0;

    if (uplo == 0 || !fb_spsv_is_valid_uplo(*uplo)) {
        *info = -1;
        return;
    }
    if (*n < 0) {
        *info = -2;
        return;
    }
    if (*nrhs < 0) {
        *info = -3;
        return;
    }
    if (*ldb < ((*n > 0) ? *n : 1)) {
        *info = -7;
        return;
    }
    if (*n == 0 || *nrhs == 0) {
        return;
    }

    dsptrf_(uplo, n, ap, ipiv, info);
    if (*info == 0) {
        dsptrs_(uplo, n, nrhs, ap, ipiv, b, ldb, info);
    }
}
