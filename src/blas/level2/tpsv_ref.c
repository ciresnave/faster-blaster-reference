/*
 * tpsv_ref.c - Packed Triangular Solve - Reference Implementation
 * 
 * Solves triangular system with packed matrix storage
 * Part of Batch 20: STPSV/DTPSV (2 operations, stubs for C/Z and transpose variants)
 */

#include "../../../include/blas_l2_reference.h"
#include <math.h>
#include <string.h>

#define SAFE_MIN 1e-15f
#define SAFE_MIN_DOUBLE 1e-308

/* ========================================================================= */
/* STPSV - BLAS Level 2: Packed Triangular Solve (Single Precision)         */
/* ========================================================================= */

void stpsv_ref(char uplo, char trans, char diag, int n,
               const float *ap, float *x, int incx)
{
    int i, j, k, kx, ix;
    float xi, sum;
    int nounit = (diag == 'N' || diag == 'n');
    
    if (n <= 0 || incx == 0) {
        return;
    }
    
    if (incx <= 0) {
        kx = 1 - (n - 1) * incx;
    } else {
        kx = 1;
    }
    
    if ((uplo == 'U' || uplo == 'u') && (trans == 'N' || trans == 'n')) {
        /* Upper, no transpose: solve U*x = b */
        ix = kx + (n - 1) * incx;
        for (i = n - 1; i >= 0; i--) {
            xi = x[ix - 1];
            
            int k_base = i * (i + 1) / 2;
            
            for (j = 0; j < i; j++) {
                xi -= ap[k_base + j] * x[kx + j * incx - 1];
            }
            
            if (nounit) {
                float aii = ap[k_base + i];
                if (fabsf(aii) <= SAFE_MIN) {
                    return;
                }
                xi /= aii;
            }
            
            x[ix - 1] = xi;
            ix -= incx;
        }
    } else if ((uplo == 'L' || uplo == 'l') && (trans == 'N' || trans == 'n')) {
        /* Lower, no transpose: solve L*x = b */
        ix = kx;
        for (i = 0; i < n; i++) {
            xi = x[ix - 1];
            
            int k_base = i + (2*n - i - 1) * i / 2;
            
            for (j = 0; j < i; j++) {
                xi -= ap[k_base - i + j] * x[kx + j * incx - 1];
            }
            
            if (nounit) {
                float aii = ap[k_base];
                if (fabsf(aii) <= SAFE_MIN) {
                    return;
                }
                xi /= aii;
            }
            
            x[ix - 1] = xi;
            ix += incx;
        }
    } else if ((uplo == 'U' || uplo == 'u') && (trans == 'T' || trans == 't')) {
        /* Upper, transpose: solve U^T*x = b */
        ix = kx;
        for (i = 0; i < n; i++) {
            xi = x[ix - 1];
            
            int k_base = i * (i + 1) / 2;
            
            if (nounit) {
                float aii = ap[k_base + i];
                if (fabsf(aii) <= SAFE_MIN) {
                    return;
                }
                xi /= aii;
            }
            
            for (j = i + 1; j < n; j++) {
                x[kx + j * incx - 1] -= ap[(j * (j + 1) / 2) + i] * xi;
            }
            
            x[ix - 1] = xi;
            ix += incx;
        }
    } else {
        /* Lower, transpose: solve L^T*x = b */
        ix = kx + (n - 1) * incx;
        for (i = n - 1; i >= 0; i--) {
            xi = x[ix - 1];
            
            int k_base = i + (2*n - i - 1) * i / 2;
            
            if (nounit) {
                float aii = ap[k_base];
                if (fabsf(aii) <= SAFE_MIN) {
                    return;
                }
                xi /= aii;
            }
            
            for (j = 0; j < i; j++) {
                x[kx + j * incx - 1] -= ap[k_base - i + j] * xi;
            }
            
            x[ix - 1] = xi;
            ix -= incx;
        }
    }
}

void cblas_stpsv(char uplo, char trans, char diag, int n,
                 const float *ap, float *x, int incx)
{
    stpsv_ref(uplo, trans, diag, n, ap, x, incx);
}

/* ========================================================================= */
/* DTPSV - BLAS Level 2: Packed Triangular Solve (Double Precision)         */
/* ========================================================================= */

void dtpsv_ref(char uplo, char trans, char diag, int n,
               const double *ap, double *x, int incx)
{
    int i, j, k, kx, ix;
    double xi, sum;
    int nounit = (diag == 'N' || diag == 'n');
    
    if (n <= 0 || incx == 0) {
        return;
    }
    
    if (incx <= 0) {
        kx = 1 - (n - 1) * incx;
    } else {
        kx = 1;
    }
    
    if ((uplo == 'U' || uplo == 'u') && (trans == 'N' || trans == 'n')) {
        ix = kx + (n - 1) * incx;
        for (i = n - 1; i >= 0; i--) {
            xi = x[ix - 1];
            
            int k_base = i * (i + 1) / 2;
            
            for (j = 0; j < i; j++) {
                xi -= ap[k_base + j] * x[kx + j * incx - 1];
            }
            
            if (nounit) {
                double aii = ap[k_base + i];
                if (fabs(aii) <= SAFE_MIN_DOUBLE) {
                    return;
                }
                xi /= aii;
            }
            
            x[ix - 1] = xi;
            ix -= incx;
        }
    } else if ((uplo == 'L' || uplo == 'l') && (trans == 'N' || trans == 'n')) {
        ix = kx;
        for (i = 0; i < n; i++) {
            xi = x[ix - 1];
            
            int k_base = i + (2*n - i - 1) * i / 2;
            
            for (j = 0; j < i; j++) {
                xi -= ap[k_base - i + j] * x[kx + j * incx - 1];
            }
            
            if (nounit) {
                double aii = ap[k_base];
                if (fabs(aii) <= SAFE_MIN_DOUBLE) {
                    return;
                }
                xi /= aii;
            }
            
            x[ix - 1] = xi;
            ix += incx;
        }
    } else if ((uplo == 'U' || uplo == 'u') && (trans == 'T' || trans == 't')) {
        ix = kx;
        for (i = 0; i < n; i++) {
            xi = x[ix - 1];
            
            int k_base = i * (i + 1) / 2;
            
            if (nounit) {
                double aii = ap[k_base + i];
                if (fabs(aii) <= SAFE_MIN_DOUBLE) {
                    return;
                }
                xi /= aii;
            }
            
            for (j = i + 1; j < n; j++) {
                x[kx + j * incx - 1] -= ap[(j * (j + 1) / 2) + i] * xi;
            }
            
            x[ix - 1] = xi;
            ix += incx;
        }
    } else {
        ix = kx + (n - 1) * incx;
        for (i = n - 1; i >= 0; i--) {
            xi = x[ix - 1];
            
            int k_base = i + (2*n - i - 1) * i / 2;
            
            if (nounit) {
                double aii = ap[k_base];
                if (fabs(aii) <= SAFE_MIN_DOUBLE) {
                    return;
                }
                xi /= aii;
            }
            
            for (j = 0; j < i; j++) {
                x[kx + j * incx - 1] -= ap[k_base - i + j] * xi;
            }
            
            x[ix - 1] = xi;
            ix -= incx;
        }
    }
}

void cblas_dtpsv(char uplo, char trans, char diag, int n,
                 const double *ap, double *x, int incx)
{
    dtpsv_ref(uplo, trans, diag, n, ap, x, incx);
}

/* ========================================================================= */
/* CTPSV - BLAS Level 2: Packed Triangular Solve (Complex Single) - Phase 5b */
/* ========================================================================= */

void ctpsv_ref(char uplo, char trans, char diag, int n,
               const float_complex *ap, float_complex *x, int incx)
{
    /* Phase 5b: Complex packed triangular solve
     * Requires: Complex arithmetic, conjugate transpose
     * Deferred to Phase 5b
     */
}

void cblas_ctpsv(char uplo, char trans, char diag, int n,
                 const float_complex *ap, float_complex *x, int incx)
{
    /* Phase 5b stub */
}

/* ========================================================================= */
/* ZTPSV - BLAS Level 2: Packed Triangular Solve (Complex Double) - Phase 5b */
/* ========================================================================= */

void ztpsv_ref(char uplo, char trans, char diag, int n,
               const double_complex *ap, double_complex *x, int incx)
{
    /* Phase 5b: Complex packed triangular solve
     * Requires: Complex arithmetic, conjugate transpose
     * Deferred to Phase 5b
     */
}

void cblas_ztpsv(char uplo, char trans, char diag, int n,
                 const double_complex *ap, double_complex *x, int incx)
{
    /* Phase 5b stub */
}
