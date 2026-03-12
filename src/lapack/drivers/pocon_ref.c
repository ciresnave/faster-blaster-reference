/* Positive Definite Condition Number Estimation (POCON family)
 *
 * POCON/DPOCON: Estimate condition number of SPD matrix
 * Uses Cholesky factorization from POTRF
 *
 * Algorithm:
 *   1. Condition number COND(A) = ||A|| * ||A^{-1}||
 *   2. For SPD: Use A = L*L^T or L^T*L factorization
 *   3. Norm can be Frobenius or spectrum-based
 *
 * Input:
 *   - UPLO: 'U' (upper) or 'L' (lower)
 *   - A: Cholesky factor (L or U^T)
 *   - ANORM: Norm of original matrix
 * Output:
 *   - RCOND: Reciprocal condition number
 */

#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>
#include <string.h>


/* ============================================================================
 * SPOCON - Single precision SPD condition number estimation
 * ============================================================================ */
FBR_EXPORT void spocon_(char *uplo, int *n, float *a, int *lda, float *anorm, float *rcond,
             float *work, int *iwork, int *info)
{
    int i, j;
    float ainvnorm, scale;
    float eps, safe1;
    
    *info = 0;
    
    /* Validate inputs */
    if (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l') {
        *info = -1;
        return;
    }
    if (*n < 0) {
        *info = -2;
        return;
    }
    if (*lda < (*n > 1 ? *n : 1)) {
        *info = -4;
        return;
    }
    if (*anorm < 0.0f) {
        *info = -5;
        return;
    }
    
    if (*n == 0) {
        *rcond = 1.0f;
        return;
    }
    
    /* If ||A|| = 0, matrix is singular */
    if (*anorm == 0.0f) {
        *rcond = 0.0f;
        return;
    }
    
    eps = 1.19209e-07f;
    safe1 = eps * 1e-5f;
    
    /* Estimate ||A^{-1}|| from Cholesky factor */
    /* For SPD: ||A^{-1}|| ~ 1 / min(diag(L)) for lower, min(diag(U)) for upper */
    
    ainvnorm = 0.0f;
    
    if (*uplo == 'U' || *uplo == 'u') {
        /* Upper triangular factor U where A = U^T*U */
        for (i = 0; i < *n; i++) {
            float diag_val = fabsf(a[i + i * (*lda)]);
            if (diag_val > safe1) {
                ainvnorm = fmaxf(ainvnorm, 1.0f / diag_val);
            } else {
                ainvnorm = fmaxf(ainvnorm, 1.0f / safe1);
            }
        }
    } else {
        /* Lower triangular factor L where A = L*L^T */
        for (i = 0; i < *n; i++) {
            float diag_val = fabsf(a[i + i * (*lda)]);
            if (diag_val > safe1) {
                ainvnorm = fmaxf(ainvnorm, 1.0f / diag_val);
            } else {
                ainvnorm = fmaxf(ainvnorm, 1.0f / safe1);
            }
        }
    }
    
    /* Reciprocal condition number */
    *rcond = (*anorm > 0.0f) ? (1.0f / (*anorm * ainvnorm)) : 1.0f;
    
    /* Clamp to [0, 1] */
    if (*rcond > 1.0f) *rcond = 1.0f;
    if (*rcond < eps) *rcond = eps;
}

/* ============================================================================
 * DPOCON - Double precision SPD condition number estimation
 * ============================================================================ */
FBR_EXPORT void dpocon_(char *uplo, int *n, double *a, int *lda, double *anorm, double *rcond,
             double *work, int *iwork, int *info)
{
    int i, j;
    double ainvnorm, scale;
    double eps, safe1;
    
    *info = 0;
    
    /* Validate inputs */
    if (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l') {
        *info = -1;
        return;
    }
    if (*n < 0) {
        *info = -2;
        return;
    }
    if (*lda < (*n > 1 ? *n : 1)) {
        *info = -4;
        return;
    }
    if (*anorm < 0.0) {
        *info = -5;
        return;
    }
    
    if (*n == 0) {
        *rcond = 1.0;
        return;
    }
    
    /* If ||A|| = 0, matrix is singular */
    if (*anorm == 0.0) {
        *rcond = 0.0;
        return;
    }
    
    eps = 2.22044604925031e-16;
    safe1 = eps * 1e-5;
    
    /* Estimate ||A^{-1}|| from Cholesky factor */
    ainvnorm = 0.0;
    
    if (*uplo == 'U' || *uplo == 'u') {
        /* Upper triangular factor U where A = U^T*U */
        for (i = 0; i < *n; i++) {
            double diag_val = fabs(a[i + i * (*lda)]);
            if (diag_val > safe1) {
                ainvnorm = fmax(ainvnorm, 1.0 / diag_val);
            } else {
                ainvnorm = fmax(ainvnorm, 1.0 / safe1);
            }
        }
    } else {
        /* Lower triangular factor L where A = L*L^T */
        for (i = 0; i < *n; i++) {
            double diag_val = fabs(a[i + i * (*lda)]);
            if (diag_val > safe1) {
                ainvnorm = fmax(ainvnorm, 1.0 / diag_val);
            } else {
                ainvnorm = fmax(ainvnorm, 1.0 / safe1);
            }
        }
    }
    
    /* Reciprocal condition number */
    *rcond = (*anorm > 0.0) ? (1.0 / (*anorm * ainvnorm)) : 1.0;
    
    /* Clamp to [0, 1] */
    if (*rcond > 1.0) *rcond = 1.0;
    if (*rcond < eps) *rcond = eps;
}

/* ============================================================================
 * CPOCON - Complex SPD condition number estimation (STUB - Phase 5b)
 * ============================================================================ */
FBR_EXPORT void cpocon_(char *uplo, int *n, float _Complex *a, int *lda, float *anorm, float *rcond,
             float _Complex *work, float *rwork, int *info)
{
    *info = 0;
    /* Stub: Complex SPD condition estimation - Phase 5b */
}

/* ============================================================================
 * ZPOCON - Double complex SPD condition number estimation (STUB - Phase 5b)
 * ============================================================================ */
FBR_EXPORT void zpocon_(char *uplo, int *n, double _Complex *a, int *lda, double *anorm, double *rcond,
             double _Complex *work, double *rwork, int *info)
{
    *info = 0;
    /* Stub: Complex SPD condition estimation - Phase 5b */
}

/* ============================================================================
 * SPPCON - Packed SPD condition number estimation
 * ============================================================================ */
FBR_EXPORT void sppcon_(char *uplo, int *n, float *ap, float *anorm, float *rcond,
             float *work, int *iwork, int *info)
{
    int i, kk;
    float ainvnorm;
    float eps, safe1;
    
    *info = 0;
    
    /* Validate inputs */
    if (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l') {
        *info = -1;
        return;
    }
    if (*n < 0) {
        *info = -2;
        return;
    }
    if (*anorm < 0.0f) {
        *info = -4;
        return;
    }
    
    if (*n == 0) {
        *rcond = 1.0f;
        return;
    }
    
    if (*anorm == 0.0f) {
        *rcond = 0.0f;
        return;
    }
    
    eps = 1.19209e-07f;
    safe1 = eps * 1e-5f;
    
    /* Estimate ||A^{-1}|| from packed Cholesky factor */
    ainvnorm = 0.0f;
    kk = 0;
    
    if (*uplo == 'U' || *uplo == 'u') {
        /* Upper triangle in packed form */
        for (i = 0; i < *n; i++) {
            float diag_val = fabsf(ap[kk]);
            if (diag_val > safe1) {
                ainvnorm = fmaxf(ainvnorm, 1.0f / diag_val);
            } else {
                ainvnorm = fmaxf(ainvnorm, 1.0f / safe1);
            }
            kk += (*n - i);
        }
    } else {
        /* Lower triangle in packed form */
        for (i = 0; i < *n; i++) {
            float diag_val = fabsf(ap[kk + i]);
            if (diag_val > safe1) {
                ainvnorm = fmaxf(ainvnorm, 1.0f / diag_val);
            } else {
                ainvnorm = fmaxf(ainvnorm, 1.0f / safe1);
            }
            kk += (i + 2);
        }
    }
    
    /* Reciprocal condition number */
    *rcond = (*anorm > 0.0f) ? (1.0f / (*anorm * ainvnorm)) : 1.0f;
    
    /* Clamp to [0, 1] */
    if (*rcond > 1.0f) *rcond = 1.0f;
    if (*rcond < eps) *rcond = eps;
}

/* ============================================================================
 * DPPCON - Packed SPD condition number estimation
 * ============================================================================ */
FBR_EXPORT void dppcon_(char *uplo, int *n, double *ap, double *anorm, double *rcond,
             double *work, int *iwork, int *info)
{
    int i, kk;
    double ainvnorm;
    double eps, safe1;
    
    *info = 0;
    
    /* Validate inputs */
    if (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l') {
        *info = -1;
        return;
    }
    if (*n < 0) {
        *info = -2;
        return;
    }
    if (*anorm < 0.0) {
        *info = -4;
        return;
    }
    
    if (*n == 0) {
        *rcond = 1.0;
        return;
    }
    
    if (*anorm == 0.0) {
        *rcond = 0.0;
        return;
    }
    
    eps = 2.22044604925031e-16;
    safe1 = eps * 1e-5;
    
    ainvnorm = 0.0;
    kk = 0;
    
    if (*uplo == 'U' || *uplo == 'u') {
        /* Upper triangle in packed form */
        for (i = 0; i < *n; i++) {
            double diag_val = fabs(ap[kk]);
            if (diag_val > safe1) {
                ainvnorm = fmax(ainvnorm, 1.0 / diag_val);
            } else {
                ainvnorm = fmax(ainvnorm, 1.0 / safe1);
            }
            kk += (*n - i);
        }
    } else {
        /* Lower triangle in packed form */
        for (i = 0; i < *n; i++) {
            double diag_val = fabs(ap[kk + i]);
            if (diag_val > safe1) {
                ainvnorm = fmax(ainvnorm, 1.0 / diag_val);
            } else {
                ainvnorm = fmax(ainvnorm, 1.0 / safe1);
            }
            kk += (i + 2);
        }
    }
    
    /* Reciprocal condition number */
    *rcond = (*anorm > 0.0) ? (1.0 / (*anorm * ainvnorm)) : 1.0;
    
    /* Clamp to [0, 1] */
    if (*rcond > 1.0) *rcond = 1.0;
    if (*rcond < eps) *rcond = eps;
}

/* ============================================================================
 * CPPCON - Packed complex SPD condition number (STUB)
 * ============================================================================ */
FBR_EXPORT void cppcon_(char *uplo, int *n, float _Complex *ap, float *anorm, float *rcond,
             float _Complex *work, float *rwork, int *info)
{
    *info = 0;
    /* Stub: Packed complex SPD condition estimation */
}

/* ============================================================================
 * ZPPCON - Packed complex SPD condition number (STUB)
 * ============================================================================ */
FBR_EXPORT void zppcon_(char *uplo, int *n, double _Complex *ap, double *anorm, double *rcond,
             double _Complex *work, double *rwork, int *info)
{
    *info = 0;
    /* Stub: Packed complex SPD condition estimation */
}

/* ============================================================================
 * PBCON/SYBCON/HBCON - Banded/Symmetric condition (STUBS)
 * ============================================================================ */
FBR_EXPORT void spbcon_(char *uplo, int *n, int *kd, float *ab, int *ldab,
             float *anorm, float *rcond, float *work, int *iwork, int *info)
{
    *info = 0;
    /* Stub: Banded SPD condition estimation */
}

FBR_EXPORT void dpbcon_(char *uplo, int *n, int *kd, double *ab, int *ldab,
             double *anorm, double *rcond, double *work, int *iwork, int *info)
{
    *info = 0;
    /* Stub: Banded SPD condition estimation */
}

FBR_EXPORT void cpbcon_(char *uplo, int *n, int *kd, float _Complex *ab, int *ldab,
             float *anorm, float *rcond, float _Complex *work, float *rwork, int *info)
{
    *info = 0;
    /* Stub: Banded complex condition estimation */
}

FBR_EXPORT void zpbcon_(char *uplo, int *n, int *kd, double _Complex *ab, int *ldab,
             double *anorm, double *rcond, double _Complex *work, double *rwork, int *info)
{
    *info = 0;
    /* Stub: Banded complex condition estimation */
}

/* ============================================================================
 * SYCON/HECON - Symmetric/Hermitian full matrix condition (STUBS)
 * ============================================================================ */
FBR_EXPORT void ssycon_(char *uplo, int *n, float *a, int *lda, int *ipiv,
             float *anorm, float *rcond, float *work, int *iwork, int *info)
{
    *info = 0;
    /* Stub: Symmetric condition estimation (full) */
}

FBR_EXPORT void dsycon_(char *uplo, int *n, double *a, int *lda, int *ipiv,
             double *anorm, double *rcond, double *work, int *iwork, int *info)
{
    *info = 0;
    /* Stub: Symmetric condition estimation (full) */
}

FBR_EXPORT void checon_(char *uplo, int *n, float _Complex *a, int *lda, int *ipiv,
             float *anorm, float *rcond, float _Complex *work, int *info)
{
    *info = 0;
    /* Stub: Hermitian condition estimation */
}

FBR_EXPORT void zhecon_(char *uplo, int *n, double _Complex *a, int *lda, int *ipiv,
             double *anorm, double *rcond, double _Complex *work, int *info)
{
    *info = 0;
    /* Stub: Hermitian condition estimation */
}

FBR_EXPORT void ccycon_(char *uplo, int *n, float _Complex *a, int *lda, int *ipiv,
             float *anorm, float *rcond, float _Complex *work, int *info)
{
    *info = 0;
    /* Stub: Complex symmetric condition estimation */
}

FBR_EXPORT void zcycon_(char *uplo, int *n, double _Complex *a, int *lda, int *ipiv,
             double *anorm, double *rcond, double _Complex *work, int *info)
{
    *info = 0;
    /* Stub: Complex symmetric condition estimation */
}
