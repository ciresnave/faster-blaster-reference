/*
 * orgqr_ref.c - Generate orthogonal/unitary matrix Q from QR factorization
 * SORGQR/DORGQR - Single/Double precision
 *
 * Generates full m x m (or m x n) matrix Q from QR factorization
 * Uses Householder reflections: Q = H_1 * H_2 * ... * H_k where each
 * H_i = I - tau_i * v_i * v_i^T
 */

#include <string.h>
#include <fbr_export.h>

/* ============================================================================
 * SORGQR - Generate Q from QR (Single Precision)
 * ============================================================================ */
FBR_EXPORT void sorgqr_(int *m, int *n, int *k,
             float *a, int *lda, const float *tau,
             float *work, int *lwork, int *info)
{
    *info = 0;
    
    if (*m <= 0 || *n <= 0 || *k <= 0) {
        return;
    }
    if (*k > *n || *n > *m) {
        *info = -3;
        return;
    }
    if (*lda < (*m > 1 ? *m : 1)) {
        *info = -5;
        return;
    }
    
    /* Initialize Q as identity, then overwrite with zeros in the upper triangle */
    for (int j = 0; j < *n; j++) {
        for (int i = 0; i < *m; i++) {
            if (i > j) {
                /* Below diagonal: copy from A (Householder vector) */
                /* Keep existing values from A below diagonal */
            } else if (i == j) {
                /* Diagonal: set to 1.0 initially */
                a[i + j * (*lda)] = 1.0f;
            } else {
                /* Above diagonal: zero out */
                a[i + j * (*lda)] = 0.0f;
            }
        }
    }
    
    /* Apply Householder reflections in reverse order to build Q */
    for (int i = *k - 1; i >= 0; i--) {
        float tau_i = tau[i];
        
        if (tau_i != 0.0f) {
            /* H_i affects rows i:m, columns i:n */
            /* Compute H_i * A where A is the current (partial) Q */
            
            /* Compute v^T * A for each column j >= i */
            for (int j = i; j < *n; j++) {
                float sum = a[i + j * (*lda)];  /* v[0] = 1 */
                for (int l = i + 1; l < *m; l++) {
                    sum += a[l + i * (*lda)] * a[l + j * (*lda)];
                }
                
                /* Update A[:,j] := A[:,j] - tau_i * v * sum */
                a[i + j * (*lda)] -= tau_i * sum;
                for (int l = i + 1; l < *m; l++) {
                    a[l + j * (*lda)] -= tau_i * a[l + i * (*lda)] * sum;
                }
            }
        }
    }
}

/* ============================================================================
 * DORGQR - Generate Q from QR (Double Precision)
 * ============================================================================ */
FBR_EXPORT void dorgqr_(int *m, int *n, int *k,
             double *a, int *lda, const double *tau,
             double *work, int *lwork, int *info)
{
    *info = 0;
    
    if (*m <= 0 || *n <= 0 || *k <= 0) {
        return;
    }
    if (*k > *n || *n > *m) {
        *info = -3;
        return;
    }
    if (*lda < (*m > 1 ? *m : 1)) {
        *info = -5;
        return;
    }
    
    /* Initialize Q as identity, then overwrite with zeros in the upper triangle */
    for (int j = 0; j < *n; j++) {
        for (int i = 0; i < *m; i++) {
            if (i > j) {
                /* Below diagonal: copy from A (Householder vector) */
                /* Keep existing values from A below diagonal */
            } else if (i == j) {
                /* Diagonal: set to 1.0 initially */
                a[i + j * (*lda)] = 1.0;
            } else {
                /* Above diagonal: zero out */
                a[i + j * (*lda)] = 0.0;
            }
        }
    }
    
    /* Apply Householder reflections in reverse order to build Q */
    for (int i = *k - 1; i >= 0; i--) {
        double tau_i = tau[i];
        
        if (tau_i != 0.0) {
            /* H_i affects rows i:m, columns i:n */
            /* Compute H_i * A where A is the current (partial) Q */
            
            /* Compute v^T * A for each column j >= i */
            for (int j = i; j < *n; j++) {
                double sum = a[i + j * (*lda)];  /* v[0] = 1 */
                for (int l = i + 1; l < *m; l++) {
                    sum += a[l + i * (*lda)] * a[l + j * (*lda)];
                }
                
                /* Update A[:,j] := A[:,j] - tau_i * v * sum */
                a[i + j * (*lda)] -= tau_i * sum;
                for (int l = i + 1; l < *m; l++) {
                    a[l + j * (*lda)] -= tau_i * a[l + i * (*lda)] * sum;
                }
            }
        }
    }
}

/* ============================================================================
 * CUNGQR/ZUNGQR - Generate unitary matrix Q (Complex) - Phase 5b
 * ============================================================================ */
FBR_EXPORT void cungqr_(int *m, int *n, int *k,
             float _Complex *a, int *lda, const float _Complex *tau,
             float _Complex *work, int *lwork, int *info)
{
    /* Phase 5b: Complex orthogonal/unitary matrix generation - Deferred */
}

FBR_EXPORT void orgqr_ref_(int *m, int *n, int *k,
             double _Complex *a, int *lda, const double _Complex *tau,
             double _Complex *work, int *lwork, int *info)
{
    /* Phase 5b: Complex orthogonal/unitary matrix generation - Deferred */
}

/* orgqr_ref: no-underscore C alias for Fortran-convention orgqr_ref_ */
FBR_EXPORT void orgqr_ref(int *m, int *n, int *k,
             double _Complex *a, int *lda, const double _Complex *tau,
             double _Complex *work, int *lwork, int *info) {
    orgqr_ref_(m, n, k, a, lda, tau, work, lwork, info);
}
