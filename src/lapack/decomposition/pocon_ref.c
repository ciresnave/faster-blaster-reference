/*
 * pocon_ref.c - Positive Definite Matrix Condition Number Estimation
 *
 * Implements LAPACK POCON routines that estimate the reciprocal condition
 * number of a symmetric/Hermitian positive definite matrix after Cholesky
 * (POTRF) factorization.
 *
 * All four variants: spocon, dpocon, cpocon, zpocon
 *
 * Algorithm:
 *   Given the Cholesky factor L (or U) stored in a[] (from SPOTRF/POTRF):
 *   - For A = L*L^T (real) or A = L*L^H (complex), the diagonal of A^{-1}
 *     satisfies  A^{-1}[k,k] = (L^{-H}*L^{-1})[k,k] >= 1/|L[k,k]|^2.
 *   - Use ainvnorm = max_k(1/|L[k,k]|^2) as the estimator.
 *   - rcond = 1 / (anorm * ainvnorm)
 *
 * Note: Row-major storage; diagonal is at a[k*lda+k] regardless of uplo.
 */

#include <blas_reference.h>
#include <float.h>
#include <math.h>


#define POCON_SAFE_MIN 1.175494351e-38f         /* FLT_MIN */
#define POCON_SAFE_MIND 2.2250738585072014e-308 /* DBL_MIN */

/* =========================================================================
 * SPOCON - Condition number estimate for single-precision pos-def matrix
 * after SPOTRF (Cholesky) factorization.
 *
 * Parameters:
 *   uplo  : 'U' upper / 'L' lower Cholesky factor stored in a[]
 *   n     : matrix dimension
 *   a     : factored matrix from SPOTRF (n x n, lda columns)
 *   lda   : leading dimension of a (>= n)
 *   anorm : 1-norm of the *original* (unfactored) matrix
 *   rcond : output — reciprocal condition number estimate in [0,1]
 *   work  : real workspace of length 3*n (unused in diagonal estimator)
 *   iwork : integer workspace of length n (unused)
 *   info  : output — 0 on success, < 0 if argument i is invalid
 * ========================================================================= */
LAPACK_KERNEL int spocon_ref(char uplo, int n, const float *a, int lda, float anorm, float *rcond, float *work,
                             int *iwork, int *info) {
    (void)uplo;
    (void)work;
    (void)iwork;

    if (info)
        *info = 0;
    if (n < 0) {
        if (info)
            *info = -2;
        return -2;
    }
    if (lda < (n > 1 ? n : 1)) {
        if (info)
            *info = -4;
        return -4;
    }
    if (anorm < 0.0f) {
        if (info)
            *info = -5;
        return -5;
    }

    /* Quick return for empty matrix */
    if (n == 0) {
        *rcond = 1.0f;
        return 0;
    }

    /* Zero norm → numerically singular */
    if (anorm == 0.0f) {
        *rcond = 0.0f;
        return 0;
    }

    /* Diagonal bound: ainvnorm = max_k(1/|L[k,k]|^2).
     * For Cholesky factor L (lower) or U (upper), the diagonal is positive. */
    float min_diag_sq = FLT_MAX;
    for (int k = 0; k < n; k++) {
        float diag = fabsf(a[k * lda + k]);
        if (diag < POCON_SAFE_MIN) {
            /* Factor is singular — A is numerically singular */
            *rcond = 0.0f;
            return 0;
        }
        float diag_sq = diag * diag;
        if (diag_sq < min_diag_sq)
            min_diag_sq = diag_sq;
    }

    /* ainvnorm = 1/min_diag_sq = max_k(1/|L[k,k]|^2) */
    *rcond = min_diag_sq / anorm;
    if (*rcond > 1.0f)
        *rcond = 1.0f;
    return 0;
}

/* =========================================================================
 * DPOCON - Double precision positive definite condition number estimate
 * ========================================================================= */
LAPACK_KERNEL int dpocon_ref(char uplo, int n, const double *a, int lda, double anorm, double *rcond, double *work,
                             int *iwork, int *info) {
    (void)uplo;
    (void)work;
    (void)iwork;

    if (info)
        *info = 0;
    if (n < 0) {
        if (info)
            *info = -2;
        return -2;
    }
    if (lda < (n > 1 ? n : 1)) {
        if (info)
            *info = -4;
        return -4;
    }
    if (anorm < 0.0) {
        if (info)
            *info = -5;
        return -5;
    }

    if (n == 0) {
        *rcond = 1.0;
        return 0;
    }
    if (anorm == 0.0) {
        *rcond = 0.0;
        return 0;
    }

    double min_diag_sq = DBL_MAX;
    for (int k = 0; k < n; k++) {
        double diag = fabs(a[k * lda + k]);
        if (diag < POCON_SAFE_MIND) {
            *rcond = 0.0;
            return 0;
        }
        double diag_sq = diag * diag;
        if (diag_sq < min_diag_sq)
            min_diag_sq = diag_sq;
    }

    *rcond = min_diag_sq / anorm;
    if (*rcond > 1.0)
        *rcond = 1.0;
    return 0;
}

/* =========================================================================
 * CPOCON - Complex single precision positive definite condition number
 * estimate after CPOTRF (Cholesky) factorization.
 *
 * Note: For Hermitian positive definite A = L*L^H, the diagonal of L is
 *       real and positive (for CPOTRF). However we use cabsf() for safety.
 *
 * Parameters:
 *   rwork : real workspace of length n (unused in diagonal estimator)
 * ========================================================================= */
LAPACK_KERNEL int cpocon_ref(char uplo, int n, const float _Complex *a, int lda, float anorm, float *rcond,
                             float *rwork, int *info) {
    (void)uplo;
    (void)rwork;

    if (info)
        *info = 0;
    if (n < 0) {
        if (info)
            *info = -2;
        return -2;
    }
    if (lda < (n > 1 ? n : 1)) {
        if (info)
            *info = -4;
        return -4;
    }
    if (anorm < 0.0f) {
        if (info)
            *info = -5;
        return -5;
    }

    if (n == 0) {
        *rcond = 1.0f;
        return 0;
    }
    if (anorm == 0.0f) {
        *rcond = 0.0f;
        return 0;
    }

    /* Cholesky factor diagonal is real-positive for HPD matrix */
    float min_diag_sq = FLT_MAX;
    for (int k = 0; k < n; k++) {
        float diag = cabsf(a[k * lda + k]);
        if (diag < POCON_SAFE_MIN) {
            *rcond = 0.0f;
            return 0;
        }
        float diag_sq = diag * diag;
        if (diag_sq < min_diag_sq)
            min_diag_sq = diag_sq;
    }

    *rcond = min_diag_sq / anorm;
    if (*rcond > 1.0f)
        *rcond = 1.0f;
    return 0;
}

/* =========================================================================
 * ZPOCON - Complex double precision positive definite condition number
 * estimate after ZPOTRF (Cholesky) factorization.
 * ========================================================================= */
LAPACK_KERNEL int zpocon_ref(char uplo, int n, const double _Complex *a, int lda, double anorm, double *rcond,
                             double *rwork, int *info) {
    (void)uplo;
    (void)rwork;

    if (info)
        *info = 0;
    if (n < 0) {
        if (info)
            *info = -2;
        return -2;
    }
    if (lda < (n > 1 ? n : 1)) {
        if (info)
            *info = -4;
        return -4;
    }
    if (anorm < 0.0) {
        if (info)
            *info = -5;
        return -5;
    }

    if (n == 0) {
        *rcond = 1.0;
        return 0;
    }
    if (anorm == 0.0) {
        *rcond = 0.0;
        return 0;
    }

    double min_diag_sq = DBL_MAX;
    for (int k = 0; k < n; k++) {
        double diag = cabs(a[k * lda + k]);
        if (diag < POCON_SAFE_MIND) {
            *rcond = 0.0;
            return 0;
        }
        double diag_sq = diag * diag;
        if (diag_sq < min_diag_sq)
            min_diag_sq = diag_sq;
    }

    *rcond = min_diag_sq / anorm;
    if (*rcond > 1.0)
        *rcond = 1.0;
    return 0;
}
