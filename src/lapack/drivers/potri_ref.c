/*
 * potri_ref.c - SPD Matrix Inversion from Cholesky - Reference Implementation
 * 
 * Computes the inverse of a symmetric positive definite matrix from Cholesky factorization
 * Part of Batch 18: SPOTRI/DPOTRI (2 operations, stubs for C/Z and banded variants)
 */

#include "../../../include/lapack_reference.h"
#include <fbr_export.h>
#include <stdlib.h>
#include <string.h>


#define SAFE_MIN 1e-15f
#define SAFE_MIN_DOUBLE 1e-308

/* ========================================================================= */
/* SPOTRI - LAPACK: SPD Matrix Inversion from Cholesky (Single Precision)   */
/* ========================================================================= */

FBR_EXPORT void spotri_(char *uplo, int *n, float *a, int *lda, int *info)
{
    int i, j, k;
    float aij, ajj;
    float *ainv;
    
    /* Validate inputs */
    *info = 0;
    if ((*uplo != 'U' && *uplo != 'u') && (*uplo != 'L' && *uplo != 'l')) {
        *info = -1;
    } else if (*n < 0) {
        *info = -2;
    } else if (*lda < 1 || *lda < *n) {
        *info = -4;
    }
    
    if (*info != 0) {
        return;
    }
    
    /* Quick return for n=0 */
    if (*n == 0) {
        return;
    }
    
    /* Allocate temporary for inverse */
    ainv = (float *)malloc((*n) * (*n) * sizeof(float));
    if (ainv == NULL) {
        *info = -2;
        return;
    }
    
    /* Initialize as identity */
    memset(ainv, 0, (*n) * (*n) * sizeof(float));
    for (i = 0; i < *n; i++) {
        ainv[i + i * (*n)] = 1.0f;
    }
    
    /* Assume input A is already Cholesky factored (L or U^T) */
    
    if ((*uplo == 'L' || *uplo == 'l')) {
        /* Lower triangular Cholesky: A = L*L^T */
        
        /* Solve L*Y = I for Y (forward substitution) */
        for (j = 0; j < *n; j++) {
            for (i = j; i < *n; i++) {
                float sum = ainv[i + j * (*n)];
                for (k = j; k < i; k++) {
                    sum -= a[i + k * (*lda)] * ainv[k + j * (*n)];
                }
                
                ajj = a[i + i * (*lda)];
                if (fabsf(ajj) <= SAFE_MIN) {
                    *info = i + 1;
                    free(ainv);
                    return;
                }
                
                ainv[i + j * (*n)] = sum / ajj;
            }
        }
        
        /* Solve L^T*X = Y for X (backward substitution) */
        for (j = 0; j < *n; j++) {
            for (i = *n - 1; i >= j; i--) {
                float sum = ainv[i + j * (*n)];
                for (k = i + 1; k < *n; k++) {
                    sum -= a[k + i * (*lda)] * ainv[k + j * (*n)];  /* L^T[i,k] = L[k,i] */
                }
                
                ajj = a[i + i * (*lda)];
                ainv[i + j * (*n)] = sum / ajj;
            }
        }
        
        /* Fill symmetric: ainv = L^{-T} * L^{-1} symmetric */
        for (i = 0; i < *n; i++) {
            for (j = i + 1; j < *n; j++) {
                ainv[i + j * (*n)] = ainv[j + i * (*n)];
            }
        }
    } else {
        /* Upper triangular Cholesky: A = U^T*U */
        
        /* Solve U^T*Y = I for Y (forward substitution on transpose) */
        for (j = 0; j < *n; j++) {
            for (i = j; i < *n; i++) {
                float sum = ainv[i + j * (*n)];
                for (k = j; k < i; k++) {
                    sum -= a[k + i * (*lda)] * ainv[k + j * (*n)];  /* U^T[i,k] = U[k,i] */
                }
                
                ajj = a[i + i * (*lda)];
                if (fabsf(ajj) <= SAFE_MIN) {
                    *info = i + 1;
                    free(ainv);
                    return;
                }
                
                ainv[i + j * (*n)] = sum / ajj;
            }
        }
        
        /* Solve U*X = Y for X (backward substitution) */
        for (j = 0; j < *n; j++) {
            for (i = *n - 1; i >= j; i--) {
                float sum = ainv[i + j * (*n)];
                for (k = i + 1; k < *n; k++) {
                    sum -= a[i + k * (*lda)] * ainv[k + j * (*n)];
                }
                
                ajj = a[i + i * (*lda)];
                ainv[i + j * (*n)] = sum / ajj;
            }
        }
        
        /* Fill symmetric: ainv = U^{-1} * U^{-T} symmetric */
        for (i = 0; i < *n; i++) {
            for (j = i + 1; j < *n; j++) {
                ainv[i + j * (*n)] = ainv[j + i * (*n)];
            }
        }
    }
    
    /* Copy back to A */
    memcpy(a, ainv, (*n) * (*n) * sizeof(float));
    free(ainv);
    *info = 0;
}

FBR_EXPORT void cblas_spotri(char uplo, int n, float *a, int lda, int *info)
{
    spotri_(&uplo, &n, a, &lda, info);
}

/* ========================================================================= */
/* DPOTRI - LAPACK: SPD Matrix Inversion from Cholesky (Double Precision)   */
/* ========================================================================= */

FBR_EXPORT void dpotri_(char *uplo, int *n, double *a, int *lda, int *info)
{
    int i, j, k;
    double aij, ajj;
    double *ainv;
    
    /* Validate inputs */
    *info = 0;
    if ((*uplo != 'U' && *uplo != 'u') && (*uplo != 'L' && *uplo != 'l')) {
        *info = -1;
    } else if (*n < 0) {
        *info = -2;
    } else if (*lda < 1 || *lda < *n) {
        *info = -4;
    }
    
    if (*info != 0) {
        return;
    }
    
    /* Quick return for n=0 */
    if (*n == 0) {
        return;
    }
    
    /* Allocate temporary for inverse */
    ainv = (double *)malloc((*n) * (*n) * sizeof(double));
    if (ainv == NULL) {
        *info = -2;
        return;
    }
    
    /* Initialize as identity */
    memset(ainv, 0, (*n) * (*n) * sizeof(double));
    for (i = 0; i < *n; i++) {
        ainv[i + i * (*n)] = 1.0;
    }
    
    if ((*uplo == 'L' || *uplo == 'l')) {
        /* Lower triangular: solve L*Y = I, then L^T*X = Y */
        
        for (j = 0; j < *n; j++) {
            for (i = j; i < *n; i++) {
                double sum = ainv[i + j * (*n)];
                for (k = j; k < i; k++) {
                    sum -= a[i + k * (*lda)] * ainv[k + j * (*n)];
                }
                
                ajj = a[i + i * (*lda)];
                if (fabs(ajj) <= SAFE_MIN_DOUBLE) {
                    *info = i + 1;
                    free(ainv);
                    return;
                }
                
                ainv[i + j * (*n)] = sum / ajj;
            }
        }
        
        for (j = 0; j < *n; j++) {
            for (i = *n - 1; i >= j; i--) {
                double sum = ainv[i + j * (*n)];
                for (k = i + 1; k < *n; k++) {
                    sum -= a[k + i * (*lda)] * ainv[k + j * (*n)];
                }
                
                ajj = a[i + i * (*lda)];
                ainv[i + j * (*n)] = sum / ajj;
            }
        }
        
        for (i = 0; i < *n; i++) {
            for (j = i + 1; j < *n; j++) {
                ainv[i + j * (*n)] = ainv[j + i * (*n)];
            }
        }
    } else {
        /* Upper triangular: solve U^T*Y = I, then U*X = Y */
        
        for (j = 0; j < *n; j++) {
            for (i = j; i < *n; i++) {
                double sum = ainv[i + j * (*n)];
                for (k = j; k < i; k++) {
                    sum -= a[k + i * (*lda)] * ainv[k + j * (*n)];
                }
                
                ajj = a[i + i * (*lda)];
                if (fabs(ajj) <= SAFE_MIN_DOUBLE) {
                    *info = i + 1;
                    free(ainv);
                    return;
                }
                
                ainv[i + j * (*n)] = sum / ajj;
            }
        }
        
        for (j = 0; j < *n; j++) {
            for (i = *n - 1; i >= j; i--) {
                double sum = ainv[i + j * (*n)];
                for (k = i + 1; k < *n; k++) {
                    sum -= a[i + k * (*lda)] * ainv[k + j * (*n)];
                }
                
                ajj = a[i + i * (*lda)];
                ainv[i + j * (*n)] = sum / ajj;
            }
        }
        
        for (i = 0; i < *n; i++) {
            for (j = i + 1; j < *n; j++) {
                ainv[i + j * (*n)] = ainv[j + i * (*n)];
            }
        }
    }
    
    memcpy(a, ainv, (*n) * (*n) * sizeof(double));
    free(ainv);
    *info = 0;
}

FBR_EXPORT void cblas_dpotri(char uplo, int n, double *a, int lda, int *info)
{
    dpotri_(&uplo, &n, a, &lda, info);
}

/* ========================================================================= */
/* CPOTRI - LAPACK: SPD Matrix Inversion from Cholesky (Complex Single) - Phase 5b */
/* ========================================================================= */

FBR_EXPORT void cpotri_(char *uplo, int *n, _Complex float *a, int *lda, int *info)
{
    /* Phase 5b: Complex SPD inversion
     * Requires: Complex arithmetic, Cholesky from CPOTRF
     * Deferred to Phase 5b
     */
}

FBR_EXPORT void cblas_cpotri(char uplo, int n, _Complex float *a, int lda, int *info)
{
    /* Phase 5b stub */
}

/* ========================================================================= */
/* ZPOTRI - LAPACK: SPD Matrix Inversion from Cholesky (Complex Double) - Phase 5b */
/* ========================================================================= */

FBR_EXPORT void zpotri_(char *uplo, int *n, _Complex double *a, int *lda, int *info)
{
    /* Phase 5b: Complex SPD inversion
     * Requires: Complex arithmetic, Cholesky from ZPOTRF
     * Deferred to Phase 5b
     */
}

FBR_EXPORT void cblas_zpotri(char uplo, int n, _Complex double *a, int lda, int *info)
{
    /* Phase 5b stub */
}

/* ========================================================================= */
/* Banded Variants - Phase 5b                                               */
/* ========================================================================= */

FBR_EXPORT void spbtri_(char *uplo, int *n, int *kd, float *ab, int *ldab, int *info)
{
    /* Phase 5b: Banded SPD inversion
     * Deferred to Phase 5b
     */
}

FBR_EXPORT void dpbtri_(char *uplo, int *n, int *kd, double *ab, int *ldab, int *info)
{
    /* Phase 5b: Banded SPD inversion
     * Deferred to Phase 5b
     */
}

/* dpotri: no-underscore C alias for Fortran-convention dpotri_ */
FBR_EXPORT void dpotri(char *uplo, int *n, double *a, int *lda, int *info) {
    dpotri_(uplo, n, a, lda, info);
}

/* spotri: no-underscore C alias for Fortran-convention spotri_ */
FBR_EXPORT void spotri(char *uplo, int *n, float *a, int *lda, int *info) {
    spotri_(uplo, n, a, lda, info);
}
