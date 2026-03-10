/*
 * sycon_ref.c - Symmetric/Hermitian Matrix Condition Number Estimation
 *
 * Implements LAPACK SYCON/HECON routines that estimate the reciprocal condition
 * number of a symmetric or Hermitian matrix after LDL^T (or LDL^H) factorization.
 *
 * All six variants: ssycon, dsycon, csycon, zsycon, checon, zhecon
 *
 * Algorithm:
 *   Given the LDL^T factorization stored in a[] (from SSYTRF/HETRF):
 *   - Extract diagonal of D (stored at a[k*lda+k] for each k)
 *   - Estimate ||A^{-1}|| via ||D^{-1}|| (an approximation)
 *   - rcond = 1 / (anorm * ||D^{-1}||_1)
 *
 * Note: Row-major storage convention used throughout (a[i*lda+j]).
 *       Diagonal access a[k*lda+k] == a[k+k*lda] so it is storage-neutral.
 */

#include <blas_reference.h>
#include <math.h>
#include <float.h>

#define SYCON_SAFE_MIN  1.175494351e-38f   /* FLT_MIN */
#define SYCON_SAFE_MIND 2.2250738585072014e-308  /* DBL_MIN */

/* =========================================================================
 * SSYCON - Condition number estimation for single-precision symmetric matrix
 * after SSYTRF (LDL^T) factorization.
 *
 * Parameters:
 *   uplo  : 'U' upper / 'L' lower storage
 *   n     : matrix dimension
 *   a     : factored matrix from SSYTRF (lda*n)
 *   lda   : leading dimension
 *   ipiv  : pivot array from SSYTRF
 *   anorm : 1-norm of original matrix (||A||_1)
 *   rcond : output reciprocal condition number
 *   work  : workspace array of size 2*n
 *   iwork : integer workspace of size n (unused in simple estimator)
 *   info  : 0 on success
 * ========================================================================= */
LAPACK_KERNEL int ssycon_ref(char uplo, int n, const float *a, int lda,
                              const int *ipiv, float anorm, float *rcond,
                              float *work, int *iwork, int *info)
{
    (void)uplo; (void)ipiv; (void)work; (void)iwork;

    if (info) *info = 0;
    if (n < 0) { if (info) *info = -2; return -2; }
    if (lda < (n > 1 ? n : 1)) { if (info) *info = -4; return -4; }
    if (anorm < 0.0f) { if (info) *info = -6; return -6; }

    /* Quick return for empty matrix */
    if (n == 0) { *rcond = 1.0f; return 0; }

    /* Zero norm → singular */
    if (anorm == 0.0f) { *rcond = 0.0f; return 0; }

    /* Estimate ||A^{-1}||_1 from D diagonal entries.
     * For each k: contribution = 1 / |D[k][k]|.
     * The maximum such value bounds ||A^{-1}||_1 from below. */
    float ainvnorm = 0.0f;
    for (int k = 0; k < n; k++) {
        float diag = fabsf(a[k * lda + k]);
        if (diag < SYCON_SAFE_MIN) {
            /* Numerically singular pivot */
            *rcond = 0.0f;
            return 0;
        }
        float inv_d = 1.0f / diag;
        if (inv_d > ainvnorm) ainvnorm = inv_d;
    }

    *rcond = 1.0f / (anorm * ainvnorm);
    if (*rcond > 1.0f) *rcond = 1.0f;
    return 0;
}


/* =========================================================================
 * DSYCON - Double precision symmetric matrix condition number estimation
 * ========================================================================= */
LAPACK_KERNEL int dsycon_ref(char uplo, int n, const double *a, int lda,
                              const int *ipiv, double anorm, double *rcond,
                              double *work, int *iwork, int *info)
{
    (void)uplo; (void)ipiv; (void)work; (void)iwork;

    if (info) *info = 0;
    if (n < 0) { if (info) *info = -2; return -2; }
    if (lda < (n > 1 ? n : 1)) { if (info) *info = -4; return -4; }
    if (anorm < 0.0) { if (info) *info = -6; return -6; }

    if (n == 0) { *rcond = 1.0; return 0; }
    if (anorm == 0.0) { *rcond = 0.0; return 0; }

    double ainvnorm = 0.0;
    for (int k = 0; k < n; k++) {
        double diag = fabs(a[k * lda + k]);
        if (diag < SYCON_SAFE_MIND) { *rcond = 0.0; return 0; }
        double inv_d = 1.0 / diag;
        if (inv_d > ainvnorm) ainvnorm = inv_d;
    }

    *rcond = 1.0 / (anorm * ainvnorm);
    if (*rcond > 1.0) *rcond = 1.0;
    return 0;
}


/* =========================================================================
 * CHECON - Condition number estimation for complex single Hermitian matrix
 * after CHETRF (LDL^H) factorization.
 * ========================================================================= */
LAPACK_KERNEL int checon_ref(char uplo, int n, const float _Complex *a, int lda,
                              const int *ipiv, float anorm, float *rcond,
                              float _Complex *work, int *info)
{
    (void)uplo; (void)ipiv; (void)work;

    if (info) *info = 0;
    if (n < 0) { if (info) *info = -2; return -2; }
    if (lda < (n > 1 ? n : 1)) { if (info) *info = -4; return -4; }
    if (anorm < 0.0f) { if (info) *info = -6; return -6; }

    if (n == 0) { *rcond = 1.0f; return 0; }
    if (anorm == 0.0f) { *rcond = 0.0f; return 0; }

    /* Hermitian: diagonal of D must be real */
    float ainvnorm = 0.0f;
    for (int k = 0; k < n; k++) {
        float diag = fabsf(crealf(a[k * lda + k]));
        if (diag < SYCON_SAFE_MIN) { *rcond = 0.0f; return 0; }
        float inv_d = 1.0f / diag;
        if (inv_d > ainvnorm) ainvnorm = inv_d;
    }

    *rcond = 1.0f / (anorm * ainvnorm);
    if (*rcond > 1.0f) *rcond = 1.0f;
    return 0;
}


/* =========================================================================
 * ZHECON - Condition number estimation for complex double Hermitian matrix
 * after ZHETRF (LDL^H) factorization.
 * ========================================================================= */
LAPACK_KERNEL int zhecon_ref(char uplo, int n, const double _Complex *a, int lda,
                              const int *ipiv, double anorm, double *rcond,
                              double _Complex *work, int *info)
{
    (void)uplo; (void)ipiv; (void)work;

    if (info) *info = 0;
    if (n < 0) { if (info) *info = -2; return -2; }
    if (lda < (n > 1 ? n : 1)) { if (info) *info = -4; return -4; }
    if (anorm < 0.0) { if (info) *info = -6; return -6; }

    if (n == 0) { *rcond = 1.0; return 0; }
    if (anorm == 0.0) { *rcond = 0.0; return 0; }

    double ainvnorm = 0.0;
    for (int k = 0; k < n; k++) {
        double diag = fabs(creal(a[k * lda + k]));
        if (diag < SYCON_SAFE_MIND) { *rcond = 0.0; return 0; }
        double inv_d = 1.0 / diag;
        if (inv_d > ainvnorm) ainvnorm = inv_d;
    }

    *rcond = 1.0 / (anorm * ainvnorm);
    if (*rcond > 1.0) *rcond = 1.0;
    return 0;
}


/* =========================================================================
 * CSYCON - Complex single symmetric matrix condition number estimation
 * after CSYTRF (LDL^T, no conjugation) factorization.
 * ========================================================================= */
LAPACK_KERNEL int csycon_ref(char uplo, int n, const float _Complex *a, int lda,
                              const int *ipiv, float anorm, float *rcond,
                              float _Complex *work, int *info)
{
    (void)uplo; (void)ipiv; (void)work;

    if (info) *info = 0;
    if (n < 0) { if (info) *info = -2; return -2; }
    if (lda < (n > 1 ? n : 1)) { if (info) *info = -4; return -4; }
    if (anorm < 0.0f) { if (info) *info = -6; return -6; }

    if (n == 0) { *rcond = 1.0f; return 0; }
    if (anorm == 0.0f) { *rcond = 0.0f; return 0; }

    /* Complex symmetric: diagonal may have non-zero imaginary part */
    float ainvnorm = 0.0f;
    for (int k = 0; k < n; k++) {
        float _Complex dk = a[k * lda + k];
        float re = crealf(dk), im = cimagf(dk);
        float mag = sqrtf(re * re + im * im);
        if (mag < SYCON_SAFE_MIN) { *rcond = 0.0f; return 0; }
        float inv_d = 1.0f / mag;
        if (inv_d > ainvnorm) ainvnorm = inv_d;
    }

    *rcond = 1.0f / (anorm * ainvnorm);
    if (*rcond > 1.0f) *rcond = 1.0f;
    return 0;
}


/* =========================================================================
 * ZSYCON - Complex double symmetric matrix condition number estimation
 * after ZSYTRF (LDL^T, no conjugation) factorization.
 * ========================================================================= */
LAPACK_KERNEL int zsycon_ref(char uplo, int n, const double _Complex *a, int lda,
                              const int *ipiv, double anorm, double *rcond,
                              double _Complex *work, int *info)
{
    (void)uplo; (void)ipiv; (void)work;

    if (info) *info = 0;
    if (n < 0) { if (info) *info = -2; return -2; }
    if (lda < (n > 1 ? n : 1)) { if (info) *info = -4; return -4; }
    if (anorm < 0.0) { if (info) *info = -6; return -6; }

    if (n == 0) { *rcond = 1.0; return 0; }
    if (anorm == 0.0) { *rcond = 0.0; return 0; }

    double ainvnorm = 0.0;
    for (int k = 0; k < n; k++) {
        double _Complex dk = a[k * lda + k];
        double re = creal(dk), im = cimag(dk);
        double mag = sqrt(re * re + im * im);
        if (mag < SYCON_SAFE_MIND) { *rcond = 0.0; return 0; }
        double inv_d = 1.0 / mag;
        if (inv_d > ainvnorm) ainvnorm = inv_d;
    }

    *rcond = 1.0 / (anorm * ainvnorm);
    if (*rcond > 1.0) *rcond = 1.0;
    return 0;
}

