#include <fbr_export.h>
#include <float.h>
#include <stdint.h>
#include <string.h>


extern void zhptrf_(char *uplo, int *n, double _Complex *ap, int *ipiv, int *info);
extern void zhptrs_(char *uplo, int *n, int *nrhs, double _Complex *ap, int *ipiv, double _Complex *b, int *ldb,
                    int *info);
extern void zhpcon_(char *uplo, int *n, double _Complex *ap, int *ipiv, double *anorm, double *rcond,
                    double _Complex *work, double *rwork, int *info);
extern void zhprfs_(char *uplo, int *n, int *nrhs, double _Complex *ap, double _Complex *afp, int *ipiv,
                    double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr,
                    double _Complex *work, double *rwork, int *info);
extern double zlanhp_(char *norm, char *uplo, int *n, double _Complex *ap, double *work);
extern void zlacpy_(char *uplo, int *m, int *n, double _Complex *a, int *lda, double _Complex *b, int *ldb);

static int fb_zhpsvx_is_valid_fact(char fact) {
    return fact == 'N' || fact == 'n' || fact == 'F' || fact == 'f';
}

static int fb_zhpsvx_is_factored(char fact) {
    return fact == 'F' || fact == 'f';
}

static int fb_zhpsvx_is_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static void fb_zhpsvx_zero_bounds(int nrhs, double *ferr, double *berr) {
    if (ferr != NULL) {
        for (int rhs = 0; rhs < nrhs; ++rhs) {
            ferr[rhs] = 0.0;
        }
    }
    if (berr != NULL) {
        for (int rhs = 0; rhs < nrhs; ++rhs) {
            berr[rhs] = 0.0;
        }
    }
}

FBR_EXPORT void zhpsvx_(char *fact, char *uplo, int *n, int *nrhs, double _Complex *ap, double _Complex *afp, int *ipiv,
                        double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *rcond, double *ferr,
                        double *berr, double _Complex *work, double *rwork, int *info) {
    char full = 'F';
    char norm = 'I';
    double anorm = 0.0;
    double local_rcond = 0.0;
    double *rcond_out = (rcond != NULL) ? rcond : &local_rcond;

    *info = 0;
    if (!fb_zhpsvx_is_valid_fact(*fact)) {
        *info = -1;
        return;
    }
    if (!fb_zhpsvx_is_valid_uplo(*uplo)) {
        *info = -2;
        return;
    }
    if (*n < 0) {
        *info = -3;
        return;
    }
    if (*nrhs < 0) {
        *info = -4;
        return;
    }
    if (*ldb < ((*n > 0) ? *n : 1)) {
        *info = -9;
        return;
    }
    if (*ldx < ((*n > 0) ? *n : 1)) {
        *info = -11;
        return;
    }

    if (*n == 0) {
        *rcond_out = 1.0;
        fb_zhpsvx_zero_bounds(*nrhs, ferr, berr);
        return;
    }

    if (!fb_zhpsvx_is_factored(*fact)) {
        size_t packed_count = ((size_t)(*n) * (size_t)(*n + 1)) / 2U;

        memcpy(afp, ap, packed_count * sizeof(*afp));
        zhptrf_(uplo, n, afp, ipiv, info);
        if (*info != 0) {
            *rcond_out = 0.0;
            return;
        }
    }

    anorm = zlanhp_(&norm, uplo, n, ap, rwork);
    zhpcon_(uplo, n, afp, ipiv, &anorm, rcond_out, work, rwork, info);

    zlacpy_(&full, n, nrhs, b, ldb, x, ldx);
    zhptrs_(uplo, n, nrhs, afp, ipiv, x, ldx, info);
    if (*info != 0) {
        return;
    }

    if (ferr != NULL && berr != NULL) {
        zhprfs_(uplo, n, nrhs, ap, afp, ipiv, b, ldb, x, ldx, ferr, berr, work, rwork, info);
    } else {
        fb_zhpsvx_zero_bounds(*nrhs, ferr, berr);
    }

    if (*rcond_out < DBL_EPSILON) {
        *info = *n + 1;
    }
}
