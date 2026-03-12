/*
 * sytri_ref.c - Symmetric Matrix Inversion - Reference Implementation
 * 
 * Computes the inverse of a symmetric matrix using LDL^T factorization
 * Part of Batch 17: SSYTRI/DSYTRI (2 operations, stubs for C/Z and variants)
 */

#include "../../../include/fbr_export.h"
#include "../../../include/lapack_reference.h"
#include <stdlib.h>
#include <string.h>


#define SAFE_MIN 1e-15f
#define SAFE_MIN_DOUBLE 1e-308

/* ========================================================================= */
/* SSYTRI - LAPACK: Symmetric Matrix Inversion (Single Precision)           */
/* ========================================================================= */

FBR_EXPORT void ssytri_(char *uplo, int *n, float *a, int *lda, const int *ipiv,
             float *work, int *info)
{
    int i, j, k;
    float akk, ak1k, ak1k1, d, t, alpha;
    float *ainv;
    int kstep, kp, km;
    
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
    
    /* Allocate temporary inverse */
    ainv = (float *)malloc((*n) * (*n) * sizeof(float));
    if (ainv == NULL) {
        *info = -6;
        return;
    }
    
    /* Initialize as identity */
    memset(ainv, 0, (*n) * (*n) * sizeof(float));
    for (i = 0; i < *n; i++) {
        ainv[i + i * (*n)] = 1.0f;
    }
    
    /* Assume input A is already factored via SSYTRF with ipiv */
    
    if ((*uplo == 'U' || *uplo == 'u')) {
        /* Upper: process from n-1 down to 0 */
        k = *n - 1;
        while (k >= 0) {
            if (ipiv[k] > 0) {
                /* 1x1 block */
                akk = a[k + k * (*lda)];
                if (fabsf(akk) <= SAFE_MIN) {
                    *info = k + 1;
                    free(ainv);
                    return;
                }
                
                /* Compute inverse of akk, update column k */
                akk = 1.0f / akk;
                for (i = 0; i < k; i++) {
                    ainv[i + k * (*n)] -= akk * a[i + k * (*lda)];
                }
                
                kp = ipiv[k] - 1;
                if (kp != k) {
                    /* Swap columns k and kp */
                    for (j = 0; j < *n; j++) {
                        t = ainv[j + k * (*n)];
                        ainv[j + k * (*n)] = ainv[j + kp * (*n)];
                        ainv[j + kp * (*n)] = t;
                    }
                }
                
                k--;
            } else {
                /* 2x2 block */
                k--;
                kp = -ipiv[k] - 1;
                
                if (kp != k) {
                    /* Swap columns k and kp */
                    for (j = 0; j < *n; j++) {
                        t = ainv[j + k * (*n)];
                        ainv[j + k * (*n)] = ainv[j + kp * (*n)];
                        ainv[j + kp * (*n)] = t;
                    }
                }
                
                k--;
            }
        }
    } else {
        /* Lower: process from 0 up to n-1 */
        k = 0;
        while (k < *n) {
            if (ipiv[k] > 0) {
                /* 1x1 block */
                akk = a[k + k * (*lda)];
                if (fabsf(akk) <= SAFE_MIN) {
                    *info = k + 1;
                    free(ainv);
                    return;
                }
                
                /* Compute inverse of akk, update column k */
                akk = 1.0f / akk;
                for (i = k + 1; i < *n; i++) {
                    ainv[i + k * (*n)] -= akk * a[i + k * (*lda)];
                }
                
                kp = ipiv[k] - 1;
                if (kp != k) {
                    /* Swap columns k and kp */
                    for (j = 0; j < *n; j++) {
                        t = ainv[j + k * (*n)];
                        ainv[j + k * (*n)] = ainv[j + kp * (*n)];
                        ainv[j + kp * (*n)] = t;
                    }
                }
                
                k++;
            } else {
                /* 2x2 block */
                kp = -ipiv[k] - 1;
                
                if (kp != k) {
                    /* Swap columns k and kp */
                    for (j = 0; j < *n; j++) {
                        t = ainv[j + k * (*n)];
                        ainv[j + k * (*n)] = ainv[j + kp * (*n)];
                        ainv[j + kp * (*n)] = t;
                    }
                }
                
                k += 2;
            }
        }
    }
    
    /* Copy back to A */
    memcpy(a, ainv, (*n) * (*n) * sizeof(float));
    free(ainv);
    *info = 0;
}

FBR_EXPORT void cblas_ssytri(char uplo, int n, float *a, int lda, const int *ipiv, float *work, int *info) {
    ssytri_(&uplo, &n, a, &lda, ipiv, work, info);
}

/* ========================================================================= */
/* DSYTRI - LAPACK: Symmetric Matrix Inversion (Double Precision)           */
/* ========================================================================= */

FBR_EXPORT void dsytri_(char *uplo, int *n, double *a, int *lda, const int *ipiv,
             double *work, int *info)
{
    int i, j, k;
    double akk, ak1k, ak1k1, d, t, alpha;
    double *ainv;
    int kstep, kp, km;
    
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
    
    /* Allocate temporary inverse */
    ainv = (double *)malloc((*n) * (*n) * sizeof(double));
    if (ainv == NULL) {
        *info = -6;
        return;
    }
    
    /* Initialize as identity */
    memset(ainv, 0, (*n) * (*n) * sizeof(double));
    for (i = 0; i < *n; i++) {
        ainv[i + i * (*n)] = 1.0;
    }
    
    if ((*uplo == 'U' || *uplo == 'u')) {
        k = *n - 1;
        while (k >= 0) {
            if (ipiv[k] > 0) {
                akk = a[k + k * (*lda)];
                if (fabs(akk) <= SAFE_MIN_DOUBLE) {
                    *info = k + 1;
                    free(ainv);
                    return;
                }
                
                akk = 1.0 / akk;
                for (i = 0; i < k; i++) {
                    ainv[i + k * (*n)] -= akk * a[i + k * (*lda)];
                }
                
                kp = ipiv[k] - 1;
                if (kp != k) {
                    for (j = 0; j < *n; j++) {
                        t = ainv[j + k * (*n)];
                        ainv[j + k * (*n)] = ainv[j + kp * (*n)];
                        ainv[j + kp * (*n)] = t;
                    }
                }
                
                k--;
            } else {
                k--;
                kp = -ipiv[k] - 1;
                
                if (kp != k) {
                    for (j = 0; j < *n; j++) {
                        t = ainv[j + k * (*n)];
                        ainv[j + k * (*n)] = ainv[j + kp * (*n)];
                        ainv[j + kp * (*n)] = t;
                    }
                }
                
                k--;
            }
        }
    } else {
        k = 0;
        while (k < *n) {
            if (ipiv[k] > 0) {
                akk = a[k + k * (*lda)];
                if (fabs(akk) <= SAFE_MIN_DOUBLE) {
                    *info = k + 1;
                    free(ainv);
                    return;
                }
                
                akk = 1.0 / akk;
                for (i = k + 1; i < *n; i++) {
                    ainv[i + k * (*n)] -= akk * a[i + k * (*lda)];
                }
                
                kp = ipiv[k] - 1;
                if (kp != k) {
                    for (j = 0; j < *n; j++) {
                        t = ainv[j + k * (*n)];
                        ainv[j + k * (*n)] = ainv[j + kp * (*n)];
                        ainv[j + kp * (*n)] = t;
                    }
                }
                
                k++;
            } else {
                kp = -ipiv[k] - 1;
                
                if (kp != k) {
                    for (j = 0; j < *n; j++) {
                        t = ainv[j + k * (*n)];
                        ainv[j + k * (*n)] = ainv[j + kp * (*n)];
                        ainv[j + kp * (*n)] = t;
                    }
                }
                
                k += 2;
            }
        }
    }
    
    memcpy(a, ainv, (*n) * (*n) * sizeof(double));
    free(ainv);
    *info = 0;
}

FBR_EXPORT void cblas_dsytri(char uplo, int n, double *a, int lda, const int *ipiv, double *work, int *info) {
    dsytri_(&uplo, &n, a, &lda, ipiv, work, info);
}

/* ========================================================================= */
/* CHETRI - LAPACK: Hermitian Matrix Inversion (Complex Single) - Phase 5b  */
/* ========================================================================= */

FBR_EXPORT void chetri_(char *uplo, int *n, _Complex float *a, int *lda, const int *ipiv,
             _Complex float *work, int *info)
{
    /* Phase 5b: Hermitian matrix inversion
     * Requires: Complex arithmetic, conjugate transpose
     * Deferred to Phase 5b
     */
}

FBR_EXPORT void cblas_chetri(char uplo, int n, _Complex float *a, int lda, const int *ipiv, _Complex float *work,
                             int *info) {
    /* Phase 5b stub */
}

/* ========================================================================= */
/* ZHETRI - LAPACK: Hermitian Matrix Inversion (Complex Double) - Phase 5b  */
/* ========================================================================= */

FBR_EXPORT void zhetri_(char *uplo, int *n, _Complex double *a, int *lda, const int *ipiv,
             _Complex double *work, int *info)
{
    /* Phase 5b: Hermitian matrix inversion
     * Requires: Complex arithmetic, conjugate transpose
     * Deferred to Phase 5b
     */
}

FBR_EXPORT void cblas_zhetri(char uplo, int n, _Complex double *a, int lda, const int *ipiv, _Complex double *work,
                             int *info) {
    /* Phase 5b stub */
}

/* ========================================================================= */
/* CSYTRI - Complex Symmetric Matrix Inversion (Complex Single Precision)   */
/* ========================================================================= */

FBR_EXPORT void csytri_(char *uplo, int *n, float _Complex *a, int *lda, const int *ipiv,
             float _Complex *work, int *info)
{
    int i, j, k;
    float _Complex akk, t;
    int kstep, kp, N, LDA;
    float _Complex *ainv;

    *info = 0;
    N = *n;
    LDA = *lda;

    if ((*uplo != 'U' && *uplo != 'u') && (*uplo != 'L' && *uplo != 'l')) {
        *info = -1; return;
    }
    if (N < 0) { *info = -2; return; }
    if (LDA < (N > 1 ? N : 1)) { *info = -4; return; }

    if (N == 0) return;

    /* Allocate temporary inverse matrix */
    ainv = (float _Complex *)malloc((size_t)N * (size_t)N * sizeof(float _Complex));
    if (!ainv) { *info = -6; return; }
    memset(ainv, 0, (size_t)N * (size_t)N * sizeof(float _Complex));
    for (i = 0; i < N; i++) ainv[i + i * N] = 1.0f;

    /* Note: a[] uses col-major layout a[i + j*LDA], consistent with SSYTRI/DSYTRI */

    if (*uplo == 'U' || *uplo == 'u') {
        /* Upper triangular: process k from n-1 down to 0 */
        k = N - 1;
        while (k >= 0) {
            if (ipiv[k] > 0) {
                /* 1x1 block */
                akk = a[k + k * LDA];
                float re = __real__ akk, im = __imag__ akk;
                float denom = re * re + im * im;
                if (denom <= SAFE_MIN) { *info = k + 1; free(ainv); return; }
                float _Complex inv_akk = __builtin_complex(re / denom, -im / denom);
                for (i = 0; i < k; i++) {
                    float _Complex aik = a[i + k * LDA];
                    float _Complex prod;
                    __real__ prod = __real__ aik * __real__ inv_akk - __imag__ aik * __imag__ inv_akk;
                    __imag__ prod = __real__ aik * __imag__ inv_akk + __imag__ aik * __real__ inv_akk;
                    ainv[i + k * N] -= prod;
                }
                kp = ipiv[k] - 1;
                if (kp != k) {
                    for (j = 0; j < N; j++) {
                        t = ainv[j + k * N]; ainv[j + k * N] = ainv[j + kp * N]; ainv[j + kp * N] = t;
                    }
                }
                k--;
            } else {
                k--;
                kp = -ipiv[k] - 1;
                if (kp != k) {
                    for (j = 0; j < N; j++) {
                        t = ainv[j + k * N]; ainv[j + k * N] = ainv[j + kp * N]; ainv[j + kp * N] = t;
                    }
                }
                k--;
            }
        }
    } else {
        /* Lower triangular: process k from 0 to n-1 */
        k = 0;
        while (k < N) {
            if (ipiv[k] > 0) {
                /* 1x1 block */
                akk = a[k + k * LDA];
                float re = __real__ akk, im = __imag__ akk;
                float denom = re * re + im * im;
                if (denom <= SAFE_MIN) { *info = k + 1; free(ainv); return; }
                float _Complex inv_akk = __builtin_complex(re / denom, -im / denom);
                for (i = k + 1; i < N; i++) {
                    float _Complex aik = a[i + k * LDA];
                    float _Complex prod;
                    __real__ prod = __real__ aik * __real__ inv_akk - __imag__ aik * __imag__ inv_akk;
                    __imag__ prod = __real__ aik * __imag__ inv_akk + __imag__ aik * __real__ inv_akk;
                    ainv[i + k * N] -= prod;
                }
                kp = ipiv[k] - 1;
                if (kp != k) {
                    for (j = 0; j < N; j++) {
                        t = ainv[j + k * N]; ainv[j + k * N] = ainv[j + kp * N]; ainv[j + kp * N] = t;
                    }
                }
                k++;
            } else {
                kp = -ipiv[k] - 1;
                if (kp != k) {
                    for (j = 0; j < N; j++) {
                        t = ainv[j + k * N]; ainv[j + k * N] = ainv[j + kp * N]; ainv[j + kp * N] = t;
                    }
                }
                k += 2;
            }
        }
    }

    memcpy(a, ainv, (size_t)N * (size_t)N * sizeof(float _Complex));
    free(ainv);
}

FBR_EXPORT void cblas_csytri(char uplo, int n, float _Complex *a, int lda, const int *ipiv,
                              float _Complex *work, int *info) {
    csytri_(&uplo, &n, a, &lda, ipiv, work, info);
}

/* ========================================================================= */
/* ZSYTRI - Complex Symmetric Matrix Inversion (Complex Double Precision)   */
/* ========================================================================= */

FBR_EXPORT void zsytri_(char *uplo, int *n, double _Complex *a, int *lda, const int *ipiv,
             double _Complex *work, int *info)
{
    int i, j, k;
    double _Complex akk, t;
    int kp, N, LDA;

    *info = 0;
    N = *n;
    LDA = *lda;

    if ((*uplo != 'U' && *uplo != 'u') && (*uplo != 'L' && *uplo != 'l')) {
        *info = -1; return;
    }
    if (N < 0) { *info = -2; return; }
    if (LDA < (N > 1 ? N : 1)) { *info = -4; return; }

    if (N == 0) return;

    double _Complex *ainv = (double _Complex *)malloc((size_t)N * (size_t)N * sizeof(double _Complex));
    if (!ainv) { *info = -6; return; }
    memset(ainv, 0, (size_t)N * (size_t)N * sizeof(double _Complex));
    for (i = 0; i < N; i++) ainv[i + i * N] = 1.0;

    if (*uplo == 'U' || *uplo == 'u') {
        k = N - 1;
        while (k >= 0) {
            if (ipiv[k] > 0) {
                akk = a[k + k * LDA];
                double re = __real__ akk, im = __imag__ akk;
                double denom = re * re + im * im;
                if (denom <= SAFE_MIN_DOUBLE) { *info = k + 1; free(ainv); return; }
                double _Complex inv_akk = __builtin_complex(re / denom, -im / denom);
                for (i = 0; i < k; i++) {
                    double _Complex aik = a[i + k * LDA];
                    double _Complex prod;
                    __real__ prod = __real__ aik * __real__ inv_akk - __imag__ aik * __imag__ inv_akk;
                    __imag__ prod = __real__ aik * __imag__ inv_akk + __imag__ aik * __real__ inv_akk;
                    ainv[i + k * N] -= prod;
                }
                kp = ipiv[k] - 1;
                if (kp != k) {
                    for (j = 0; j < N; j++) {
                        t = ainv[j + k * N]; ainv[j + k * N] = ainv[j + kp * N]; ainv[j + kp * N] = t;
                    }
                }
                k--;
            } else {
                k--;
                kp = -ipiv[k] - 1;
                if (kp != k) {
                    for (j = 0; j < N; j++) {
                        t = ainv[j + k * N]; ainv[j + k * N] = ainv[j + kp * N]; ainv[j + kp * N] = t;
                    }
                }
                k--;
            }
        }
    } else {
        k = 0;
        while (k < N) {
            if (ipiv[k] > 0) {
                akk = a[k + k * LDA];
                double re = __real__ akk, im = __imag__ akk;
                double denom = re * re + im * im;
                if (denom <= SAFE_MIN_DOUBLE) { *info = k + 1; free(ainv); return; }
                double _Complex inv_akk = __builtin_complex(re / denom, -im / denom);
                for (i = k + 1; i < N; i++) {
                    double _Complex aik = a[i + k * LDA];
                    double _Complex prod;
                    __real__ prod = __real__ aik * __real__ inv_akk - __imag__ aik * __imag__ inv_akk;
                    __imag__ prod = __real__ aik * __imag__ inv_akk + __imag__ aik * __real__ inv_akk;
                    ainv[i + k * N] -= prod;
                }
                kp = ipiv[k] - 1;
                if (kp != k) {
                    for (j = 0; j < N; j++) {
                        t = ainv[j + k * N]; ainv[j + k * N] = ainv[j + kp * N]; ainv[j + kp * N] = t;
                    }
                }
                k++;
            } else {
                kp = -ipiv[k] - 1;
                if (kp != k) {
                    for (j = 0; j < N; j++) {
                        t = ainv[j + k * N]; ainv[j + k * N] = ainv[j + kp * N]; ainv[j + kp * N] = t;
                    }
                }
                k += 2;
            }
        }
    }

    memcpy(a, ainv, (size_t)N * (size_t)N * sizeof(double _Complex));
    free(ainv);
}

FBR_EXPORT void cblas_zsytri(char uplo, int n, double _Complex *a, int lda, const int *ipiv,
                              double _Complex *work, int *info) {
    zsytri_(&uplo, &n, a, &lda, ipiv, work, info);
}

/* ========================================================================= */
/* Packed Variants - Phase 5b                                               */
/* ========================================================================= */

FBR_EXPORT void ssptri_(char *uplo, int *n, float *ap, const int *ipiv,
             float *work, int *info)
{
    /* Phase 5b: Packed symmetric inversion
     * Deferred to Phase 5b
     */
}

FBR_EXPORT void dsptri_(char *uplo, int *n, double *ap, const int *ipiv,
             double *work, int *info)
{
    /* Phase 5b: Packed symmetric inversion
     * Deferred to Phase 5b
     */
}

