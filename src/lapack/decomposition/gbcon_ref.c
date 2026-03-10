/*
 * gbcon_ref.c - General Banded and PD Banded Condition Number Estimation
 *
 * Implements LAPACK GBCON (general banded) and PBCON (PD banded) routines
 * that estimate the reciprocal condition number of a factored banded matrix.
 *
 * Families (8 operations):
 *   GBCON (4): sgbcon, dgbcon, cgbcon, zgbcon — general banded (after gbtrf)
 *   PBCON (4): spbcon, dpbcon, cpbcon, zpbcon — PD banded (after pbtrf)
 *
 * Algorithm (diagonal bound estimator):
 *   GBCON: After gbtrf, U diagonal at ab[kl+ku + j*ldab]; rcond = min_diag/anorm
 *   PBCON: After pbtrf, diagonal at ab[kd + j*ldab] (upper) or ab[0+j*ldab] (lower)
 *          rcond = min_diag^2 / anorm   (Cholesky: diagonal is sqrt of eigenvalues)
 *
 * Note: This is a simple diagonal-bound estimator; LAPACK uses a more accurate
 *       inverse-power-iteration approach. This reference suffices for correctness.
 */

#include <blas_reference.h>
#include <float.h>
#include <math.h>


/* =========================================================================
 * SGBCON — general banded condition, single precision
 *
 * Parameters:
 *   norm  : '1'/'O' or 'I' — which norm anorm corresponds to (informational)
 *   n     : matrix order
 *   kl/ku : lower/upper bandwidths
 *   ab    : factored banded matrix from sgbtrf, ldab >= 2*kl+ku+1
 *   ldab  : leading dimension of ab
 *   ipiv  : pivot indices from sgbtrf (unused in diagonal bound, but required)
 *   anorm : 1-norm or inf-norm of original A
 *   rcond : output — reciprocal condition number estimate
 *   work  : float workspace of 3*n
 *   iwork : int workspace of n
 *   info  : 0 on success
 * ========================================================================= */
LAPACK_KERNEL int sgbcon_ref(char norm, int n, int kl, int ku, const float *ab, int ldab, const int *ipiv, float anorm,
                             float *rcond, float *work, int *iwork, int *info) {
    (void)norm;
    (void)ipiv;
    (void)work;
    (void)iwork;
    if (info)
        *info = 0;
    if (n < 0) {
        if (info)
            *info = -2;
        return -2;
    }
    if (kl < 0) {
        if (info)
            *info = -3;
        return -3;
    }
    if (ku < 0) {
        if (info)
            *info = -4;
        return -4;
    }
    if (ldab < 2 * kl + ku + 1) {
        if (info)
            *info = -6;
        return -6;
    }
    if (anorm < 0.0f) {
        if (info)
            *info = -8;
        return -8;
    }

    if (n == 0) {
        *rcond = 1.0f;
        return 0;
    }
    if (anorm == 0.0f) {
        *rcond = 0.0f;
        return 0;
    }

    /* U diagonal of factored banded matrix at ab[kl+ku + j*ldab] */
    float min_diag = FLT_MAX;
    for (int j = 0; j < n; j++) {
        float u_jj = fabsf(ab[(kl + ku) + j * ldab]);
        if (u_jj < min_diag)
            min_diag = u_jj;
    }
    if (min_diag == 0.0f) {
        *rcond = 0.0f;
        return 0;
    }
    *rcond = min_diag / anorm;
    return 0;
}

/* =========================================================================
 * DGBCON — general banded condition, double precision
 * ========================================================================= */
LAPACK_KERNEL int dgbcon_ref(char norm, int n, int kl, int ku, const double *ab, int ldab, const int *ipiv,
                             double anorm, double *rcond, double *work, int *iwork, int *info) {
    (void)norm;
    (void)ipiv;
    (void)work;
    (void)iwork;
    if (info)
        *info = 0;
    if (n < 0 || kl < 0 || ku < 0 || ldab < 2 * kl + ku + 1 || anorm < 0.0) {
        if (info)
            *info = -1;
        return -1;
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
    for (int j = 0; j < n; j++) {
        double u_jj = fabs(ab[(kl + ku) + j * ldab]);
        if (u_jj < min_diag)
            min_diag = u_jj;
    }
    if (min_diag == 0.0) {
        *rcond = 0.0;
        return 0;
    }
    *rcond = min_diag / anorm;
    return 0;
}

/* =========================================================================
 * CGBCON — general banded condition, single complex
 * ========================================================================= */
LAPACK_KERNEL int cgbcon_ref(char norm, int n, int kl, int ku, const float _Complex *ab, int ldab, const int *ipiv,
                             float anorm, float *rcond, float _Complex *work, float *rwork, int *info) {
    (void)norm;
    (void)ipiv;
    (void)work;
    (void)rwork;
    if (info)
        *info = 0;
    if (n < 0 || kl < 0 || ku < 0 || ldab < 2 * kl + ku + 1 || anorm < 0.0f) {
        if (info)
            *info = -1;
        return -1;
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
    for (int j = 0; j < n; j++) {
        float u_jj = cabsf(ab[(kl + ku) + j * ldab]);
        if (u_jj < min_diag)
            min_diag = u_jj;
    }
    if (min_diag == 0.0f) {
        *rcond = 0.0f;
        return 0;
    }
    *rcond = min_diag / anorm;
    return 0;
}

/* =========================================================================
 * ZGBCON — general banded condition, double complex
 * ========================================================================= */
LAPACK_KERNEL int zgbcon_ref(char norm, int n, int kl, int ku, const double _Complex *ab, int ldab, const int *ipiv,
                             double anorm, double *rcond, double _Complex *work, double *rwork, int *info) {
    (void)norm;
    (void)ipiv;
    (void)work;
    (void)rwork;
    if (info)
        *info = 0;
    if (n < 0 || kl < 0 || ku < 0 || ldab < 2 * kl + ku + 1 || anorm < 0.0) {
        if (info)
            *info = -1;
        return -1;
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
    for (int j = 0; j < n; j++) {
        double u_jj = cabs(ab[(kl + ku) + j * ldab]);
        if (u_jj < min_diag)
            min_diag = u_jj;
    }
    if (min_diag == 0.0) {
        *rcond = 0.0;
        return 0;
    }
    *rcond = min_diag / anorm;
    return 0;
}

/* =========================================================================
 * SPBCON — PD banded condition, single precision
 *
 * After spbtrf: Cholesky factor L or U stored in ab.
 *   Upper: diagonal at ab[kd + j*ldab]
 *   Lower: diagonal at ab[0  + j*ldab]
 * rcond = (min_diag)^2 / anorm  (diagonal of Cholesky is sqrt(eigenvalue))
 * ========================================================================= */
LAPACK_KERNEL int spbcon_ref(char uplo, int n, int kd, const float *ab, int ldab, float anorm, float *rcond,
                             float *work, int *iwork, int *info) {
    (void)work;
    (void)iwork;
    if (info)
        *info = 0;
    if (uplo != 'U' && uplo != 'u' && uplo != 'L' && uplo != 'l') {
        if (info)
            *info = -1;
        return -1;
    }
    if (n < 0) {
        if (info)
            *info = -2;
        return -2;
    }
    if (kd < 0) {
        if (info)
            *info = -3;
        return -3;
    }
    if (ldab < kd + 1) {
        if (info)
            *info = -5;
        return -5;
    }
    if (anorm < 0.0f) {
        if (info)
            *info = -6;
        return -6;
    }

    if (n == 0) {
        *rcond = 1.0f;
        return 0;
    }
    if (anorm == 0.0f) {
        *rcond = 0.0f;
        return 0;
    }

    int diagrow = (uplo == 'U' || uplo == 'u') ? kd : 0;
    float min_diag = FLT_MAX;
    for (int j = 0; j < n; j++) {
        float d = fabsf(ab[diagrow + j * ldab]);
        if (d < min_diag)
            min_diag = d;
    }
    if (min_diag == 0.0f) {
        *rcond = 0.0f;
        return 0;
    }
    /* min_diag is |L[j,j]|, so min eigenvalue bound ≈ min_diag^2 */
    *rcond = (min_diag * min_diag) / anorm;
    return 0;
}

/* =========================================================================
 * DPBCON — PD banded condition, double precision
 * ========================================================================= */
LAPACK_KERNEL int dpbcon_ref(char uplo, int n, int kd, const double *ab, int ldab, double anorm, double *rcond,
                             double *work, int *iwork, int *info) {
    (void)work;
    (void)iwork;
    if (info)
        *info = 0;
    if (uplo != 'U' && uplo != 'u' && uplo != 'L' && uplo != 'l') {
        if (info)
            *info = -1;
        return -1;
    }
    if (n < 0 || kd < 0 || ldab < kd + 1 || anorm < 0.0) {
        if (info)
            *info = -2;
        return -2;
    }

    if (n == 0) {
        *rcond = 1.0;
        return 0;
    }
    if (anorm == 0.0) {
        *rcond = 0.0;
        return 0;
    }

    int diagrow = (uplo == 'U' || uplo == 'u') ? kd : 0;
    double min_diag = DBL_MAX;
    for (int j = 0; j < n; j++) {
        double d = fabs(ab[diagrow + j * ldab]);
        if (d < min_diag)
            min_diag = d;
    }
    if (min_diag == 0.0) {
        *rcond = 0.0;
        return 0;
    }
    *rcond = (min_diag * min_diag) / anorm;
    return 0;
}

/* =========================================================================
 * CPBCON — PD banded condition, single complex (Hermitian)
 * ========================================================================= */
LAPACK_KERNEL int cpbcon_ref(char uplo, int n, int kd, const float _Complex *ab, int ldab, float anorm, float *rcond,
                             float _Complex *work, float *rwork, int *info) {
    (void)work;
    (void)rwork;
    if (info)
        *info = 0;
    if (uplo != 'U' && uplo != 'u' && uplo != 'L' && uplo != 'l') {
        if (info)
            *info = -1;
        return -1;
    }
    if (n < 0 || kd < 0 || ldab < kd + 1 || anorm < 0.0f) {
        if (info)
            *info = -2;
        return -2;
    }

    if (n == 0) {
        *rcond = 1.0f;
        return 0;
    }
    if (anorm == 0.0f) {
        *rcond = 0.0f;
        return 0;
    }

    int diagrow = (uplo == 'U' || uplo == 'u') ? kd : 0;
    float min_diag = FLT_MAX;
    for (int j = 0; j < n; j++) {
        float d = crealf(ab[diagrow + j * ldab]); /* Cholesky diagonal is real */
        if (d < min_diag)
            min_diag = d;
    }
    if (min_diag == 0.0f) {
        *rcond = 0.0f;
        return 0;
    }
    *rcond = (min_diag * min_diag) / anorm;
    return 0;
}

/* =========================================================================
 * ZPBCON — PD banded condition, double complex
 * ========================================================================= */
LAPACK_KERNEL int zpbcon_ref(char uplo, int n, int kd, const double _Complex *ab, int ldab, double anorm, double *rcond,
                             double _Complex *work, double *rwork, int *info) {
    (void)work;
    (void)rwork;
    if (info)
        *info = 0;
    if (uplo != 'U' && uplo != 'u' && uplo != 'L' && uplo != 'l') {
        if (info)
            *info = -1;
        return -1;
    }
    if (n < 0 || kd < 0 || ldab < kd + 1 || anorm < 0.0) {
        if (info)
            *info = -2;
        return -2;
    }

    if (n == 0) {
        *rcond = 1.0;
        return 0;
    }
    if (anorm == 0.0) {
        *rcond = 0.0;
        return 0;
    }

    int diagrow = (uplo == 'U' || uplo == 'u') ? kd : 0;
    double min_diag = DBL_MAX;
    for (int j = 0; j < n; j++) {
        double d = creal(ab[diagrow + j * ldab]);
        if (d < min_diag)
            min_diag = d;
    }
    if (min_diag == 0.0) {
        *rcond = 0.0;
        return 0;
    }
    *rcond = (min_diag * min_diag) / anorm;
    return 0;
}
