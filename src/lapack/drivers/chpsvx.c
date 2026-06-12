#include <fbr_export.h>
#include <float.h>
#include <stdint.h>
#include <string.h>


extern void chptrf_(char *uplo, int *n, float _Complex *ap, int *ipiv, int *info);
extern void chptrs_(char *uplo, int *n, int *nrhs, float _Complex *ap, int *ipiv, float _Complex *b, int *ldb,
                    int *info);
extern void chpcon_(char *uplo, int *n, float _Complex *ap, int *ipiv, float *anorm, float *rcond, float _Complex *work,
                    float *rwork, int *info);
extern void chprfs_(char *uplo, int *n, int *nrhs, float _Complex *ap, float _Complex *afp, int *ipiv,
                    float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr,
                    float _Complex *work, float *rwork, int *info);
extern float clanhp_(char *norm, char *uplo, int *n, float _Complex *ap, float *work);
extern void clacpy_(char *uplo, int *m, int *n, float _Complex *a, int *lda, float _Complex *b, int *ldb);

static int fb_chpsvx_is_valid_fact(char fact) {
    return fact == 'N' || fact == 'n' || fact == 'F' || fact == 'f';
}

static int fb_chpsvx_is_factored(char fact) {
    return fact == 'F' || fact == 'f';
}

static int fb_chpsvx_is_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static void fb_chpsvx_zero_bounds(int nrhs, float *ferr, float *berr) {
    if (ferr != NULL) {
        for (int rhs = 0; rhs < nrhs; ++rhs) {
            ferr[rhs] = 0.0F;
        }
    }
    if (berr != NULL) {
        for (int rhs = 0; rhs < nrhs; ++rhs) {
            berr[rhs] = 0.0F;
        }
    }
}

FBR_EXPORT void chpsvx_(char *fact, char *uplo, int *n, int *nrhs, float _Complex *ap, float _Complex *afp, int *ipiv,
                        float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *rcond, float *ferr,
                        float *berr, float _Complex *work, float *rwork, int *info) {
    char full = 'F';
    char norm = 'I';
    float anorm = 0.0F;
    float local_rcond = 0.0F;
    float *rcond_out = (rcond != NULL) ? rcond : &local_rcond;

    *info = 0;
    if (!fb_chpsvx_is_valid_fact(*fact)) {
        *info = -1;
        return;
    }
    if (!fb_chpsvx_is_valid_uplo(*uplo)) {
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
        *rcond_out = 1.0F;
        fb_chpsvx_zero_bounds(*nrhs, ferr, berr);
        return;
    }

    if (!fb_chpsvx_is_factored(*fact)) {
        size_t packed_count = ((size_t)(*n) * (size_t)(*n + 1)) / 2U;

        memcpy(afp, ap, packed_count * sizeof(*afp));
        chptrf_(uplo, n, afp, ipiv, info);
        if (*info != 0) {
            *rcond_out = 0.0F;
            return;
        }
    }

    anorm = clanhp_(&norm, uplo, n, ap, rwork);
    chpcon_(uplo, n, afp, ipiv, &anorm, rcond_out, work, rwork, info);

    clacpy_(&full, n, nrhs, b, ldb, x, ldx);
    chptrs_(uplo, n, nrhs, afp, ipiv, x, ldx, info);
    if (*info != 0) {
        return;
    }

    if (ferr != NULL && berr != NULL) {
        chprfs_(uplo, n, nrhs, ap, afp, ipiv, b, ldb, x, ldx, ferr, berr, work, rwork, info);
    } else {
        fb_chpsvx_zero_bounds(*nrhs, ferr, berr);
    }

    if (*rcond_out < FLT_EPSILON) {
        *info = *n + 1;
    }
}
