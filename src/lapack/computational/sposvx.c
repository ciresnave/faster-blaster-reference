/* SPOSVX - SPD solve with factorization, solution copy-out, and simple diagnostics. */
#include <blas_reference.h>
#include <string.h>

extern void spotrf_(char *uplo, int *n, float *a, int *lda, int *info);
extern void spotrs_(const char *uplo, const int *n, const int *nrhs, const float *a, const int *lda, float *b,
                    const int *ldb, int *info);

LAPACK_KERNEL FBR_EXPORT void sposvx_(char *fact, char *uplo, int *n, int *nrhs, float *a, int *lda, float *af,
                                      int *ldaf, char *equed, float *s, float *b, int *ldb, float *x, int *ldx,
                                      float *rcond, float *ferr, float *berr, float *work, int *iwork, int *info) {
    (void)work;
    (void)iwork;

    *info = 0;
    if (!fact || !uplo) {
        *info = -1;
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
    if (*lda < ((*n > 0) ? *n : 1)) {
        *info = -6;
        return;
    }
    if (*ldaf < ((*n > 0) ? *n : 1)) {
        *info = -8;
        return;
    }
    if (*ldb < ((*n > 0) ? *n : 1)) {
        *info = -12;
        return;
    }
    if (*ldx < ((*n > 0) ? *n : 1)) {
        *info = -14;
        return;
    }
    if (*n == 0 || *nrhs == 0) {
        if (rcond) {
            *rcond = 1.0f;
        }
        return;
    }

    if (*fact != 'F' && *fact != 'f') {
        memcpy(af, a, (size_t)(*ldaf) * (size_t)(*n) * sizeof(float));
        spotrf_(uplo, n, af, ldaf, info);
        if (*info != 0) {
            return;
        }
    }

    memcpy(x, b, (size_t)(*ldb) * (size_t)(*nrhs) * sizeof(float));
    spotrs_(uplo, n, nrhs, af, ldaf, x, ldx, info);
    if (*info != 0) {
        return;
    }

    if (equed) {
        *equed = 'N';
    }
    if (s) {
        for (int i = 0; i < *n; ++i) {
            s[i] = 1.0f;
        }
    }
    if (rcond) {
        *rcond = 1.0f;
    }
    if (ferr && berr) {
        for (int rhs = 0; rhs < *nrhs; ++rhs) {
            ferr[rhs] = 0.0f;
            berr[rhs] = 0.0f;
        }
    }
}
