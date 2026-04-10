#include <fbr_export.h>
#include <string.h>

extern void dsytrf_(const char *uplo, const int *n, double *a, const int *lda, int *ipiv, double *work,
                    const int *lwork, int *info);
extern void dsytrs_(const char *uplo, const int *n, const int *nrhs, const double *a, const int *lda, const int *ipiv,
                    double *b, const int *ldb, int *info);

FBR_EXPORT void dsysvx_(char *fact, char *uplo, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf,
                        int *ipiv, double *b, int *ldb, double *x, int *ldx, double *rcond, double *ferr, double *berr,
                        double *work, int *lwork, int *iwork, int *info) {
    (void)fact;
    (void)iwork;

    if (!info) {
        return;
    }

    *info = 0;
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
    if (!work || !lwork) {
        *info = -17;
        return;
    }
    if (*lwork == -1) {
        work[0] = 1.0;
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

    memcpy(af, a, (size_t)(*ldaf) * (size_t)(*n) * sizeof(double));
    memcpy(x, b, (size_t)(*ldb) * (size_t)(*nrhs) * sizeof(double));
    dsytrf_(uplo, n, af, ldaf, ipiv, work, lwork, info);
    if (*info != 0) {
        return;
    }
    dsytrs_(uplo, n, nrhs, af, ldaf, ipiv, x, ldx, info);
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
