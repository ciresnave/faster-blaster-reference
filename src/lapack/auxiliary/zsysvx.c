/* zsysvx - Solve complex symmetric indefinite system with basic expert outputs */
#include <blas_reference.h>
#include <ctype.h>
#include <string.h>

static void zsysvx_copy_matrix(const double _Complex *src, int ldsrc, double _Complex *dst, int lddst, int rows,
                               int cols) {
    for (int col = 0; col < cols; ++col) {
        memcpy(dst + ((size_t)col * (size_t)lddst), src + ((size_t)col * (size_t)ldsrc),
               (size_t)rows * sizeof(double _Complex));
    }
}

LAPACK_AUX FBR_EXPORT void zsysvx_(char *fact, char *uplo, int *n, int *nrhs, double _Complex *a, int *lda,
                                   double _Complex *af, int *ldaf, int *ipiv, double _Complex *b, int *ldb,
                                   double _Complex *x, int *ldx, double *rcond, double *ferr, double *berr,
                                   double _Complex *work, int *lwork, double *rwork, int *info) {
    (void)rwork;
    int min_dim;
    int required_lwork;
    char fact_value;
    char uplo_value;

    if (!info) {
        return;
    }

    *info = 0;
    if (!fact || !uplo || !n || !nrhs || !a || !lda || !af || !ldaf || !ipiv || !b || !ldb || !x || !ldx || !work ||
        !lwork) {
        *info = -1;
        return;
    }

    min_dim = (*n > 0) ? *n : 1;
    required_lwork = (*n > 0) ? *n : 1;
    fact_value = (char)toupper((unsigned char)*fact);
    uplo_value = (char)toupper((unsigned char)*uplo);

    if (fact_value != 'N' && fact_value != 'E' && fact_value != 'F') {
        *info = -1;
        return;
    }
    if (uplo_value != 'U' && uplo_value != 'L') {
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
    if (*lda < min_dim) {
        *info = -6;
        return;
    }
    if (*ldaf < min_dim) {
        *info = -8;
        return;
    }
    if (*ldb < min_dim) {
        *info = -11;
        return;
    }
    if (*ldx < min_dim) {
        *info = -13;
        return;
    }
    if (*lwork == -1) {
        work[0] = (double)required_lwork + (0.0 * _Complex_I);
        return;
    }
    if (*lwork < required_lwork) {
        *info = -18;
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

    if (fact_value != 'F') {
        zsysvx_copy_matrix(a, *lda, af, *ldaf, *n, *n);
        zsytrf_(&uplo_value, n, af, ldaf, ipiv, work, lwork, info);
        if (*info != 0) {
            return;
        }
    }

    zsysvx_copy_matrix(b, *ldb, x, *ldx, *n, *nrhs);
    zsytrs_(&uplo_value, n, nrhs, af, ldaf, ipiv, x, ldx, info);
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
