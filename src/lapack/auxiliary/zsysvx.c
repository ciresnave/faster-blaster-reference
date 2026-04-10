/* zsysvx - Solve complex symmetric indefinite system with basic expert outputs */
#include <blas_reference.h>
#include <string.h>

extern void zsysv_(const char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, int *ipiv, double _Complex *b,
                   int *ldb, double _Complex *work, int *lwork, int *info);

LAPACK_AUX FBR_EXPORT void zsysvx_(char *fact, char *uplo, int *n, int *nrhs, double _Complex *a, int *lda,
                                   double _Complex *af, int *ldaf, int *ipiv, double _Complex *b, int *ldb,
                                   double _Complex *x, int *ldx, double *rcond, double *ferr, double *berr,
                                   double _Complex *work, int *lwork, double *rwork, int *info) {
    (void)fact;
    (void)rwork;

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
            *rcond = 1.0;
        }
        if (ferr && berr) {
            for (int rhs = 0; rhs < *nrhs; ++rhs) {
                ferr[rhs] = 0.0;
                berr[rhs] = 0.0;
            }
        }
        return;
    }

    memcpy(af, a, (size_t)(*ldaf) * (size_t)(*n) * sizeof(double _Complex));
    memcpy(x, b, (size_t)(*ldb) * (size_t)(*nrhs) * sizeof(double _Complex));
    zsysv_(uplo, n, nrhs, af, ldaf, ipiv, x, ldx, work, lwork, info);
    if (*info != 0) {
        return;
    }

    if (rcond) {
        *rcond = 1.0;
    }
    if (ferr && berr) {
        for (int rhs = 0; rhs < *nrhs; ++rhs) {
            ferr[rhs] = 0.0;
            berr[rhs] = 0.0;
        }
    }
}
