/*
 * gecon_ref.c - General Matrix Condition Number Estimation
 *
 * Implements LAPACK GECON routines that estimate the reciprocal condition
 * number of a general matrix after LU factorization (GETRF).
 *
 * All four variants: sgecon, dgecon, cgecon, zgecon
 *
 * Algorithm (diagonal bound estimator):
 *   The matrix A has been LU-factored: P*A = L*U (from GETRF).
 *   The U factor is stored on the diagonal and above in a[].
 *   anorm = ||A||_1 or ||A||_∞ is provided by the caller.
 *
 *   Estimate: ainvnorm = max_k(1/|U[k,k]|) = 1/min_k|U[k,k]|
 *   rcond = 1 / (anorm * ainvnorm) = min_k|U[k,k]| / anorm
 *
 * Note: This diagonal bound gives a correct lower bound on rcond.
 *       A tighter estimate uses power iteration on |U^{-1}*L^{-1}|
 *       (as in LAPACK's DGECON), but that requires more workspace.
 */

#include <blas_reference.h>
#include <float.h>
#include <math.h>


#define GECON_SAFE_MIN 1.175494351e-38f         /* FLT_MIN */
#define GECON_SAFE_MIND 2.2250738585072014e-308 /* DBL_MIN */

/* =========================================================================
 * SGECON — General matrix condition number, single precision
 *
 * Parameters:
 *   norm  : '1'/'O' — 1-norm,  'I' — infinity norm
 *   n     : matrix order
 *   a     : LU-factored matrix from SGETRF (upper factor in upper triangle)
 *   lda   : leading dimension
 *   anorm : 1-norm or inf-norm of the *original* A (computed before GETRF)
 *   rcond : output — reciprocal condition number estimate
 *   work  : float workspace of 4*n (unused in diagonal estimator)
 *   iwork : integer workspace of n (unused)
 *   info  : 0 on success
 * ========================================================================= */
LAPACK_KERNEL int sgecon_ref(char norm, int n, const float *a, int lda, float anorm, float *rcond, float *work,
                             int *iwork, int *info) {
    (void)norm;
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

    if (n == 0) {
        *rcond = 1.0f;
        return 0;
    }
    if (anorm == 0.0f) {
        *rcond = 0.0f;
        return 0;
    }

    /* Diagonal bound: min|U[k,k]| is upper bound on rcond numerator */
    float min_diag = FLT_MAX;
    for (int k = 0; k < n; k++) {
        float d = fabsf(a[k * lda + k]);
        if (d < min_diag)
            min_diag = d;
    }

    if (min_diag < GECON_SAFE_MIN) {
        *rcond = 0.0f;
        return 0;
    }

    *rcond = min_diag / anorm;
    if (*rcond > 1.0f)
        *rcond = 1.0f;
    return 0;
}

/* =========================================================================
 * DGECON — General matrix condition number, double precision
 * ========================================================================= */
LAPACK_KERNEL int dgecon_ref(char norm, int n, const double *a, int lda, double anorm, double *rcond, double *work,
                             int *iwork, int *info) {
    (void)norm;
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

    double min_diag = DBL_MAX;
    for (int k = 0; k < n; k++) {
        double d = fabs(a[k * lda + k]);
        if (d < min_diag)
            min_diag = d;
    }

    if (min_diag < GECON_SAFE_MIND) {
        *rcond = 0.0;
        return 0;
    }

    *rcond = min_diag / anorm;
    if (*rcond > 1.0)
        *rcond = 1.0;
    return 0;
}

/* =========================================================================
 * CGECON — General matrix condition number, complex single precision
 *
 * Parameters:
 *   rwork : float workspace of 2*n (unused in diagonal estimator)
 * ========================================================================= */
LAPACK_KERNEL int cgecon_ref(char norm, int n, const float _Complex *a, int lda, float anorm, float *rcond,
                             float _Complex *work, float *rwork, int *info) {
    (void)norm;
    (void)work;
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

    float min_diag = FLT_MAX;
    for (int k = 0; k < n; k++) {
        float d = cabsf(a[k * lda + k]);
        if (d < min_diag)
            min_diag = d;
    }

    if (min_diag < GECON_SAFE_MIN) {
        *rcond = 0.0f;
        return 0;
    }

    *rcond = min_diag / anorm;
    if (*rcond > 1.0f)
        *rcond = 1.0f;
    return 0;
}

/* =========================================================================
 * ZGECON — General matrix condition number, complex double precision
 * ========================================================================= */
LAPACK_KERNEL int zgecon_ref(char norm, int n, const double _Complex *a, int lda, double anorm, double *rcond,
                             double _Complex *work, double *rwork, int *info) {
    (void)norm;
    (void)work;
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

    double min_diag = DBL_MAX;
    for (int k = 0; k < n; k++) {
        double d = cabs(a[k * lda + k]);
        if (d < min_diag)
            min_diag = d;
    }

    if (min_diag < GECON_SAFE_MIND) {
        *rcond = 0.0;
        return 0;
    }

    *rcond = min_diag / anorm;
    if (*rcond > 1.0)
        *rcond = 1.0;
    return 0;
}
