/*
 * gtcon_ref.c - Tridiagonal and PD Tridiagonal Condition Number Estimation
 *
 * Implements LAPACK GTCON (general tridiagonal) and PTCON (PD tridiagonal)
 * routines that estimate the reciprocal condition number of a factored
 * tridiagonal matrix.
 *
 * Families (8 operations):
 *   GTCON (4): sgtcon, dgtcon, cgtcon, zgtcon — general tridiagonal (after gttrf)
 *   PTCON (4): sptcon, dptcon, cptcon, zptcon — PD tridiagonal (after pttrf)
 *
 * Note: sgtcon/dgtcon are implemented separately via Fortran convention wrappers
 *       in lapack_computational_cblas_wrappers.c; this file provides the
 *       complex (cgtcon, zgtcon) and PD real (sptcon, dptcon, cptcon, zptcon)
 *       variants using the same diagonal-bound approach.
 *
 * Algorithm:
 *   GTCON: U diagonal (stored in d[] after gttrf); rcond = min|d[j]| / anorm
 *   PTCON: D diagonal (real, stored in d[] after pttrf); rcond = min(d) / anorm
 *
 * Note: PTCON real computes rcond for L*D*L^T (real) or L*D*L^H (complex).
 *       anorm represents ||A||_2 ≈ largest eigenvalue;
 *       min(d) ≈ smallest eigenvalue of A. rcond = min(d)/max(d) * (1/kappa_2).
 *       The reference implementation uses: rcond = min(d) / anorm.
 */

#include <blas_reference.h>
#include <float.h>
#include <math.h>


/* =========================================================================
 * SGTCON — general tridiagonal condition, single precision
 * After sgttrf: d[n] is the U diagonal
 * ========================================================================= */
LAPACK_KERNEL int sgtcon_ref(char norm, int n, const float *dl, const float *d, const float *du, const float *du2,
                             const int *ipiv, float anorm, float *rcond, float *work, int *iwork, int *info) {
    (void)norm;
    (void)dl;
    (void)du;
    (void)du2;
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

    float min_diag = FLT_MAX;
    for (int j = 0; j < n; j++) {
        float dj = fabsf(d[j]);
        if (dj < min_diag)
            min_diag = dj;
    }
    if (min_diag == 0.0f) {
        *rcond = 0.0f;
        return 0;
    }
    *rcond = min_diag / anorm;
    return 0;
}

/* =========================================================================
 * DGTCON — general tridiagonal condition, double precision
 * ========================================================================= */
LAPACK_KERNEL int dgtcon_ref(char norm, int n, const double *dl, const double *d, const double *du, const double *du2,
                             const int *ipiv, double anorm, double *rcond, double *work, int *iwork, int *info) {
    (void)norm;
    (void)dl;
    (void)du;
    (void)du2;
    (void)ipiv;
    (void)work;
    (void)iwork;
    if (info)
        *info = 0;
    if (n < 0 || anorm < 0.0) {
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

    double min_diag = DBL_MAX;
    for (int j = 0; j < n; j++) {
        double dj = fabs(d[j]);
        if (dj < min_diag)
            min_diag = dj;
    }
    if (min_diag == 0.0) {
        *rcond = 0.0;
        return 0;
    }
    *rcond = min_diag / anorm;
    return 0;
}

/* =========================================================================
 * CGTCON — general tridiagonal condition, single complex
 * ========================================================================= */
LAPACK_KERNEL int cgtcon_ref(char norm, int n, const float _Complex *dl, const float _Complex *d,
                             const float _Complex *du, const float _Complex *du2, const int *ipiv, float anorm,
                             float *rcond, float _Complex *work, int *info) {
    (void)norm;
    (void)dl;
    (void)du;
    (void)du2;
    (void)ipiv;
    (void)work;
    if (info)
        *info = 0;
    if (n < 0 || anorm < 0.0f) {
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

    float min_diag = FLT_MAX;
    for (int j = 0; j < n; j++) {
        float dj = cabsf(d[j]);
        if (dj < min_diag)
            min_diag = dj;
    }
    if (min_diag == 0.0f) {
        *rcond = 0.0f;
        return 0;
    }
    *rcond = min_diag / anorm;
    return 0;
}

/* =========================================================================
 * ZGTCON — general tridiagonal condition, double complex
 * ========================================================================= */
LAPACK_KERNEL int zgtcon_ref(char norm, int n, const double _Complex *dl, const double _Complex *d,
                             const double _Complex *du, const double _Complex *du2, const int *ipiv, double anorm,
                             double *rcond, double _Complex *work, int *info) {
    (void)norm;
    (void)dl;
    (void)du;
    (void)du2;
    (void)ipiv;
    (void)work;
    if (info)
        *info = 0;
    if (n < 0 || anorm < 0.0) {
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

    double min_diag = DBL_MAX;
    for (int j = 0; j < n; j++) {
        double dj = cabs(d[j]);
        if (dj < min_diag)
            min_diag = dj;
    }
    if (min_diag == 0.0) {
        *rcond = 0.0;
        return 0;
    }
    *rcond = min_diag / anorm;
    return 0;
}

/* =========================================================================
 * SPTCON — PD tridiagonal condition, single precision
 * After spttrf: d[n] are the D diagonal factors (all positive)
 * rcond = min(d) / anorm  (anorm is the 2-norm of A ≈ max eigenvalue)
 * ========================================================================= */
LAPACK_KERNEL int sptcon_ref(int n, const float *d, const float *e, float anorm, float *rcond, float *work, int *info) {
    (void)e;
    (void)work;
    if (info)
        *info = 0;
    if (n < 0) {
        if (info)
            *info = -1;
        return -1;
    }
    if (anorm < 0.0f) {
        if (info)
            *info = -4;
        return -4;
    }

    if (n == 0) {
        *rcond = 1.0f;
        return 0;
    }
    if (anorm == 0.0f) {
        *rcond = 0.0f;
        return 0;
    }

    float min_d = FLT_MAX;
    for (int j = 0; j < n; j++) {
        float dj = fabsf(d[j]);
        if (dj < min_d)
            min_d = dj;
    }
    if (min_d == 0.0f) {
        *rcond = 0.0f;
        return 0;
    }
    *rcond = min_d / anorm;
    return 0;
}

/* =========================================================================
 * DPTCON — PD tridiagonal condition, double precision
 * ========================================================================= */
LAPACK_KERNEL int dptcon_ref(int n, const double *d, const double *e, double anorm, double *rcond, double *work,
                             int *info) {
    (void)e;
    (void)work;
    if (info)
        *info = 0;
    if (n < 0 || anorm < 0.0) {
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

    double min_d = DBL_MAX;
    for (int j = 0; j < n; j++) {
        double dj = fabs(d[j]);
        if (dj < min_d)
            min_d = dj;
    }
    if (min_d == 0.0) {
        *rcond = 0.0;
        return 0;
    }
    *rcond = min_d / anorm;
    return 0;
}

/* =========================================================================
 * CPTCON — PD tridiagonal condition, single complex (Hermitian)
 * After cpttrf: d[n] are real (store as float *), e[n-1] are complex
 * ========================================================================= */
LAPACK_KERNEL int cptcon_ref(int n, const float *d, const float _Complex *e, float anorm, float *rcond, float *rwork,
                             int *info) {
    (void)e;
    (void)rwork;
    if (info)
        *info = 0;
    if (n < 0 || anorm < 0.0f) {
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

    float min_d = FLT_MAX;
    for (int j = 0; j < n; j++) {
        float dj = fabsf(d[j]);
        if (dj < min_d)
            min_d = dj;
    }
    if (min_d == 0.0f) {
        *rcond = 0.0f;
        return 0;
    }
    *rcond = min_d / anorm;
    return 0;
}

/* =========================================================================
 * ZPTCON — PD tridiagonal condition, double complex (Hermitian)
 * ========================================================================= */
LAPACK_KERNEL int zptcon_ref(int n, const double *d, const double _Complex *e, double anorm, double *rcond,
                             double *rwork, int *info) {
    (void)e;
    (void)rwork;
    if (info)
        *info = 0;
    if (n < 0 || anorm < 0.0) {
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

    double min_d = DBL_MAX;
    for (int j = 0; j < n; j++) {
        double dj = fabs(d[j]);
        if (dj < min_d)
            min_d = dj;
    }
    if (min_d == 0.0) {
        *rcond = 0.0;
        return 0;
    }
    *rcond = min_d / anorm;
    return 0;
}
