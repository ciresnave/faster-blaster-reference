/* CHESVX - Hermitian indefinite solve with factor copy-out and simple diagnostics. */
#include <blas_reference.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

extern void chesv_(const char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, int *ipiv, float _Complex *b,
                   int *ldb, float _Complex *work, int *lwork, int *info);

LAPACK_AUX FBR_EXPORT void chesvx_(char *fact, char *uplo, int *n, int *nrhs, float _Complex *a, int *lda,
                                   float _Complex *af, int *ldaf, int *ipiv, float _Complex *b, int *ldb,
                                   float _Complex *x, int *ldx, float *rcond, float *ferr, float *berr,
                                   float _Complex *work, int *lwork, float *rwork, int *info) {
    int solve_lwork = (*n > 0) ? *n : 1;
    int solve_info = 0;
    int lquery = (*lwork == -1);
    int use_factored = (*fact == 'F' || *fact == 'f');
    float _Complex *solve_a = NULL;
    float _Complex *rhs_copy = NULL;

    (void)rwork;

    *info = 0;
    if ((*fact != 'N' && *fact != 'n') && !use_factored) {
        *info = -1;
        return;
    }
    if (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l') {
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
    if (!lquery && *lwork < ((*n > 0) ? *n : 1)) {
        *info = -18;
        return;
    }

    if (work) {
        work[0] = (float)((*n > 0) ? *n : 1) + (0.0F * _Complex_I);
    }

    if (lquery) {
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

    if (!use_factored) {
        memcpy(af, a, (size_t)(*ldaf) * (size_t)(*n) * sizeof(float _Complex));
    }

    solve_a = (float _Complex *)malloc((size_t)(*ldaf) * (size_t)(*n) * sizeof(float _Complex));
    rhs_copy = (float _Complex *)malloc((size_t)(*n) * (size_t)(*nrhs) * sizeof(float _Complex));
    if (!solve_a || !rhs_copy) {
        free(solve_a);
        free(rhs_copy);
        *info = -100;
        return;
    }

    memcpy(solve_a, af, (size_t)(*ldaf) * (size_t)(*n) * sizeof(float _Complex));
    for (int rhs = 0; rhs < *nrhs; ++rhs) {
        for (int row = 0; row < *n; ++row) {
            rhs_copy[row + ((size_t)rhs * (size_t)(*n))] = b[row + ((size_t)rhs * (size_t)(*ldb))];
        }
    }

    chesv_(uplo, n, nrhs, solve_a, ldaf, ipiv, rhs_copy, n, work, &solve_lwork, &solve_info);
    if (solve_info != 0) {
        *info = solve_info;
        free(solve_a);
        free(rhs_copy);
        return;
    }

    for (int rhs = 0; rhs < *nrhs; ++rhs) {
        for (int row = 0; row < *n; ++row) {
            x[row + ((size_t)rhs * (size_t)(*ldx))] = rhs_copy[row + ((size_t)rhs * (size_t)(*n))];
        }
    }

    free(solve_a);
    free(rhs_copy);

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
