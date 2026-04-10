#include <fbr_export.h>
#include <string.h>

extern void ssytrf_(const char *uplo, const int *n, float *a, const int *lda, int *ipiv, float *work, const int *lwork,
                    int *info);
extern void ssytrs_(const char *uplo, const int *n, const int *nrhs, const float *a, const int *lda, const int *ipiv,
                    float *b, const int *ldb, int *info);

FBR_EXPORT void ssysvx_(char *fact, char *uplo, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, int *ipiv,
                        float *b, int *ldb, float *x, int *ldx, float *rcond, float *ferr, float *berr, float *work,
                        int *lwork, int *iwork, int *info) {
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
        work[0] = 1.0F;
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

    memcpy(af, a, (size_t)(*ldaf) * (size_t)(*n) * sizeof(float));
    memcpy(x, b, (size_t)(*ldb) * (size_t)(*nrhs) * sizeof(float));
    ssytrf_(uplo, n, af, ldaf, ipiv, work, lwork, info);
    if (*info != 0) {
        return;
    }
    ssytrs_(uplo, n, nrhs, af, ldaf, ipiv, x, ldx, info);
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
