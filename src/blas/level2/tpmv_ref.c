/*
 * tpmv_ref.c - Packed Triangular Matrix-Vector - Reference Implementation
 * 
 * Computes triangular matrix-vector product with packed storage
 * Part of Batch 19: STPMV/DTPMV (2 operations, stubs for C/Z and transpose variants)
 */

#include "../../../include/blas_l2_reference.h"
#include <math.h>
#include <string.h>

#define SAFE_MIN 1e-15f
#define SAFE_MIN_DOUBLE 1e-308

/* ========================================================================= */
/* STPMV - BLAS Level 2: Packed Triangular Matrix-Vector (Single Precision) */
/* ========================================================================= */

void stpmv_ref(char uplo, char trans, char diag, int n,
               const float *ap, float *x, int incx)
{
    int i, j, k, kx, ix, jx;
    float sum;
    int nounit = (diag == 'N' || diag == 'n');
    
    if (n <= 0 || incx == 0) {
        return;
    }
    
    /* Compute starting index */
    if (incx <= 0) {
        kx = 1 - (n - 1) * incx;
    } else {
        kx = 1;
    }
    
    if ((uplo == 'U' || uplo == 'u') && (trans == 'N' || trans == 'n')) {
        /* Upper, no transpose: x := U*x */
        ix = kx + (n - 1) * incx;
        for (i = n - 1; i >= 0; i--) {
            sum = x[ix - 1];
            jx = kx;
            
            /* A is stored: row i occupies ap[k..k+i] where k = i*(i+1)/2 + 1 - based */
            int k_base = i * (i + 1) / 2;  /* 0-based indexing into upper triangle */
            
            for (j = 0; j <= i; j++) {
                sum += ap[k_base + j] * x[jx - 1];
                jx += incx;
            }
            
            if (nounit) {
                sum /= ap[k_base + i];
            }
            
            x[ix - 1] = sum;
            ix -= incx;
        }
    } else if ((uplo == 'L' || uplo == 'l') && (trans == 'N' || trans == 'n')) {
        /* Lower, no transpose: x := L*x */
        ix = kx;
        for (i = 0; i < n; i++) {
            sum = x[ix - 1];
            jx = kx;
            
            /* A is stored: row i starts at ap[k] where k = i + (n-1-i)*(n-i)/2 - based */
            int k_base = i + (2*n - i - 1) * i / 2;  /* 0-based column-major packed */
            
            for (j = 0; j <= i; j++) {
                sum += ap[k_base - i + j] * x[jx - 1];
                jx += incx;
            }
            
            if (nounit) {
                sum /= ap[k_base];
            }
            
            x[ix - 1] = sum;
            ix += incx;
        }
    } else if ((uplo == 'U' || uplo == 'u') && (trans == 'T' || trans == 't')) {
        /* Upper, transpose: x := U^T*x */
        ix = kx;
        for (i = 0; i < n; i++) {
            sum = x[ix - 1];
            
            int k_base = i * (i + 1) / 2;
            for (j = 0; j < i; j++) {
                sum -= ap[k_base + j] * x[kx + j * incx - 1];
            }
            
            if (nounit) {
                sum /= ap[k_base + i];
            }
            
            x[ix - 1] = sum;
            ix += incx;
        }
    } else {
        /* Lower, transpose: x := L^T*x */
        ix = kx + (n - 1) * incx;
        for (i = n - 1; i >= 0; i--) {
            sum = x[ix - 1];
            
            int k_base = i + (2*n - i - 1) * i / 2;
            for (j = i + 1; j < n; j++) {
                sum -= ap[k_base + (j - i)] * x[kx + j * incx - 1];
            }
            
            if (nounit) {
                sum /= ap[k_base];
            }
            
            x[ix - 1] = sum;
            ix -= incx;
        }
    }
}

void cblas_stpmv(char uplo, char trans, char diag, int n,
                 const float *ap, float *x, int incx)
{
    stpmv_ref(uplo, trans, diag, n, ap, x, incx);
}

/* ========================================================================= */
/* DTPMV - BLAS Level 2: Packed Triangular Matrix-Vector (Double Precision) */
/* ========================================================================= */

void dtpmv_ref(char uplo, char trans, char diag, int n,
               const double *ap, double *x, int incx)
{
    int i, j, k, kx, ix, jx;
    double sum;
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
            sum = x[ix - 1];
            jx = kx;
            
            int k_base = i * (i + 1) / 2;
            
            for (j = 0; j <= i; j++) {
                sum += ap[k_base + j] * x[jx - 1];
                jx += incx;
            }
            
            if (nounit) {
                sum /= ap[k_base + i];
            }
            
            x[ix - 1] = sum;
            ix -= incx;
        }
    } else if ((uplo == 'L' || uplo == 'l') && (trans == 'N' || trans == 'n')) {
        ix = kx;
        for (i = 0; i < n; i++) {
            sum = x[ix - 1];
            jx = kx;
            
            int k_base = i + (2*n - i - 1) * i / 2;
            
            for (j = 0; j <= i; j++) {
                sum += ap[k_base - i + j] * x[jx - 1];
                jx += incx;
            }
            
            if (nounit) {
                sum /= ap[k_base];
            }
            
            x[ix - 1] = sum;
            ix += incx;
        }
    } else if ((uplo == 'U' || uplo == 'u') && (trans == 'T' || trans == 't')) {
        ix = kx;
        for (i = 0; i < n; i++) {
            sum = x[ix - 1];
            
            int k_base = i * (i + 1) / 2;
            for (j = 0; j < i; j++) {
                sum -= ap[k_base + j] * x[kx + j * incx - 1];
            }
            
            if (nounit) {
                sum /= ap[k_base + i];
            }
            
            x[ix - 1] = sum;
            ix += incx;
        }
    } else {
        ix = kx + (n - 1) * incx;
        for (i = n - 1; i >= 0; i--) {
            sum = x[ix - 1];
            
            int k_base = i + (2*n - i - 1) * i / 2;
            for (j = i + 1; j < n; j++) {
                sum -= ap[k_base + (j - i)] * x[kx + j * incx - 1];
            }
            
            if (nounit) {
                sum /= ap[k_base];
            }
            
            x[ix - 1] = sum;
            ix -= incx;
        }
    }
}

void cblas_dtpmv(char uplo, char trans, char diag, int n,
                 const double *ap, double *x, int incx)
{
    dtpmv_ref(uplo, trans, diag, n, ap, x, incx);
}

/* ========================================================================= */
/* CTPMV - BLAS Level 2: Packed Triangular Matrix-Vector (Complex Single) - Phase 5b */
/* ========================================================================= */

void ctpmv_ref(char uplo, char trans, char diag, int n,
               const float_complex *ap, float_complex *x, int incx)
{
    /* Phase 5b: Complex packed triangular matrix-vector
     * Requires: Complex arithmetic, conjugate transpose
     * Deferred to Phase 5b
     */
}

void cblas_ctpmv(char uplo, char trans, char diag, int n,
                 const float_complex *ap, float_complex *x, int incx)
{
    /* Phase 5b stub */
}

/* ========================================================================= */
/* ZTPMV - BLAS Level 2: Packed Triangular Matrix-Vector (Complex Double) - Phase 5b */
/* ========================================================================= */

void ztpmv_ref(char uplo, char trans, char diag, int n,
               const double_complex *ap, double_complex *x, int incx)
{
    /* Phase 5b: Complex packed triangular matrix-vector
     * Requires: Complex arithmetic, conjugate transpose
     * Deferred to Phase 5b
     */
}

void cblas_ztpmv(char uplo, char trans, char diag, int n,
                 const double_complex *ap, double_complex *x, int incx)
{
    /* Phase 5b stub */
}
