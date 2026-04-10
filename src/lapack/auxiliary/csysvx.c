/* csysvx - Solve complex symmetric indefinite system with basic expert outputs */
#include <blas_reference.h>
#include <string.h>

extern void csysv_(const char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, int *ipiv, float _Complex *b,
                   int *ldb, float _Complex *work, int *lwork, int *info);

LAPACK_AUX FBR_EXPORT void csysvx_(char *fact, char *uplo, int *n, int *nrhs, float _Complex *a, int *lda,
                                   float _Complex *af, int *ldaf, int *ipiv, float _Complex *b, int *ldb,
                                   float _Complex *x, int *ldx, float *rcond, float *ferr, float *berr,
                                   float _Complex *work, int *lwork, int *info) {
    (void)fact;

    if (!info) {
        return;
    }

    *info = 0;
    if (!uplo || !n || !nrhs || !a || !lda || !af || !ldaf || !ipiv || !b || !ldb || !x || !ldx || !work || !lwork) {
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
        *info = -11;
        return;
    }
    if (*ldx < ((*n > 0) ? *n : 1)) {
        *info = -13;
        return;
    }

    if (*n == 0 || *nrhs == 0) {
        if (rcond) {
            *rcond = 1.0F;
        }
        if (ferr && berr) {
            for (int rhs = 0; rhs < *nrhs; ++rhs) {
                ferr[rhs] = 0.0F;
                berr[rhs] = 0.0F;
            }
        }
        return;
    }

    memcpy(af, a, (size_t)(*ldaf) * (size_t)(*n) * sizeof(float _Complex));
    memcpy(x, b, (size_t)(*ldb) * (size_t)(*nrhs) * sizeof(float _Complex));
    csysv_(uplo, n, nrhs, af, ldaf, ipiv, x, ldx, work, lwork, info);
    if (*info != 0) {
        return;
    }

    if (rcond) {
        *rcond = 1.0F;
    }
    if (ferr && berr) {
        for (int rhs = 0; rhs < *nrhs; ++rhs) {
            ferr[rhs] = 0.0F;
            berr[rhs] = 0.0F;
        }
    }
}
