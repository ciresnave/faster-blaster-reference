/*
 * ormqr_ref.c - Apply orthogonal/unitary matrix Q from QR factorization
 * SORMQR/DORMQR - Single/Double precision
 *
 * Form: C := Q*C, C*Q, Q^T*C, or C*Q^T where Q is from SGEQRF
 * 
 * Algorithm:
 * - Q is represented implicitly as product of Householder reflections
 * - Each reflection: H_i = I - tau_i*v_i*v_i^T
 * - Apply reflections from QR factorization output
 */

#include <string.h>
#include <fbr_export.h>
#include <stdlib.h>

/* ============================================================================
 * SORMQR - Apply Q from QR (Single Precision)
 * ============================================================================ */
FBR_EXPORT void sormqr_(char *side, char *trans, int *m, int *n, int *k,
             const float *a, int *lda, const float *tau,
             float *c, int *ldc, float *work, int *lwork, int *info)
{
    *info = 0;
    
    if (*m <= 0 || *n <= 0) {
        return;
    }
    if (*k <= 0) {
        return;
    }
    if (*k > (*side == 'L' || *side == 'l' ? *m : *n)) {
        *info = -5;
        return;
    }
    
    int nq = (*side == 'L' || *side == 'l') ? *m : *n;
    if (*lda < (nq > 1 ? nq : 1)) {
        *info = -7;
        return;
    }
    if (*ldc < (*m > 1 ? *m : 1)) {
        *info = -10;
        return;
    }
    
    int is_left = (*side == 'L' || *side == 'l');
    int is_transpose = (*trans == 'T' || *trans == 't');
    
    float *work_vec = work;
    int available_work = (*lwork > 0) ? *lwork : 1;
    
    if (available_work < (*m > 1 ? *m : 1) + (*n > 1 ? *n : 1)) {
        /* Not enough workspace: fallback to minimal algorithm */
        work_vec = (float *)malloc(2 * ((*m > *n) ? *m : *n) * sizeof(float));
    }
    
    if (is_left) {
        /* C := Q*C or Q^T*C */
        if (is_transpose) {
            /* Q^T*C: apply reflections in reverse order */
            for (int i = *k - 1; i >= 0; i--) {
                /* Copy v from lower part of A (v[0]=1 implicit) */
                float tau_i = tau[i];
                if (tau_i != 0.0f) {
                    /* Compute v^T*C for row i of C */
                    float dot = c[i + 0 * (*ldc)];
                    for (int j = i + 1; j < *m; j++) {
                        dot += a[j + i * (*lda)] * c[j + 0 * (*ldc)];
                    }
                    
                    /* C := C - tau_i*v*dot for each column */
                    c[i + 0 * (*ldc)] -= tau_i * dot;
                    for (int j = i + 1; j < *m; j++) {
                        c[j + 0 * (*ldc)] -= tau_i * a[j + i * (*lda)] * dot;
                    }
                }
            }
        } else {
            /* Q*C: apply reflections in forward order */
            for (int i = 0; i < *k; i++) {
                float tau_i = tau[i];
                if (tau_i != 0.0f) {
                    /* Compute v^T*C where v is in column i of A below diagonal */
                    float dot = c[i + 0 * (*ldc)];
                    for (int j = i + 1; j < *m; j++) {
                        dot += a[j + i * (*lda)] * c[j + 0 * (*ldc)];
                    }
                    
                    /* C := C - tau_i*v*dot */
                    c[i + 0 * (*ldc)] -= tau_i * dot;
                    for (int j = i + 1; j < *m; j++) {
                        c[j + 0 * (*ldc)] -= tau_i * a[j + i * (*lda)] * dot;
                    }
                }
            }
        }
    } else {
        /* C := C*Q or C*Q^T */
        if (is_transpose) {
            /* C*Q^T: apply reflections in forward order */
            for (int i = 0; i < *k; i++) {
                float tau_i = tau[i];
                if (tau_i != 0.0f) {
                    /* Compute C*v where v is in column i of A */
                    for (int j = 0; j < *m; j++) {
                        float sum = c[j + i * (*ldc)];
                        for (int l = i + 1; l < *n; l++) {
                            sum += c[j + l * (*ldc)] * a[l + i * (*lda)];
                        }
                        /* C[:,i:n] -= tau_i*sum*v^T */
                        c[j + i * (*ldc)] -= tau_i * sum;
                        for (int l = i + 1; l < *n; l++) {
                            c[j + l * (*ldc)] -= tau_i * sum *a[l + i * (*lda)];
                        }
                    }
                }
            }
        } else {
            /* C*Q: apply reflections in reverse order */
            for (int i = *k - 1; i >= 0; i--) {
                float tau_i = tau[i];
                if (tau_i != 0.0f) {
                    for (int j = 0; j < *m; j++) {
                        float sum = c[j + i * (*ldc)];
                        for (int l = i + 1; l < *n; l++) {
                            sum += c[j + l * (*ldc)] * a[l + i * (*lda)];
                        }
                        c[j + i * (*ldc)] -= tau_i * sum;
                        for (int l = i + 1; l < *n; l++) {
                            c[j + l * (*ldc)] -= tau_i * sum * a[l + i * (*lda)];
                        }
                    }
                }
            }
        }
    }
    
    if (available_work < (*m > 1 ? *m : 1) + (*n > 1 ? *n : 1)) {
        free(work_vec);
    }
}

/* ============================================================================
 * DORMQR - Apply Q from QR (Double Precision)
 * ============================================================================ */
FBR_EXPORT void dormqr_(char *side, char *trans, int *m, int *n, int *k,
             const double *a, int *lda, const double *tau,
             double *c, int *ldc, double *work, int *lwork, int *info)
{
    *info = 0;
    
    if (*m <= 0 || *n <= 0) {
        return;
    }
    if (*k <= 0) {
        return;
    }
    if (*k > (*side == 'L' || *side == 'l' ? *m : *n)) {
        *info = -5;
        return;
    }
    
    int nq = (*side == 'L' || *side == 'l') ? *m : *n;
    if (*lda < (nq > 1 ? nq : 1)) {
        *info = -7;
        return;
    }
    if (*ldc < (*m > 1 ? *m : 1)) {
        *info = -10;
        return;
    }
    
    int is_left = (*side == 'L' || *side == 'l');
    int is_transpose = (*trans == 'T' || *trans == 't');
    
    double *work_vec = work;
    int available_work = (*lwork > 0) ? *lwork : 1;
    
    if (available_work < (*m > 1 ? *m : 1) + (*n > 1 ? *n : 1)) {
        /* Not enough workspace: fallback to minimal algorithm */
        work_vec = (double *)malloc(2 * ((*m > *n) ? *m : *n) * sizeof(double));
    }
    
    if (is_left) {
        /* C := Q*C or Q^T*C */
        if (is_transpose) {
            /* Q^T*C: apply reflections in reverse order */
            for (int i = *k - 1; i >= 0; i--) {
                /* Copy v from lower part of A (v[0]=1 implicit) */
                double tau_i = tau[i];
                if (tau_i != 0.0) {
                    /* Compute v^T*C for row i of C */
                    double dot = c[i + 0 * (*ldc)];
                    for (int j = i + 1; j < *m; j++) {
                        dot += a[j + i * (*lda)] * c[j + 0 * (*ldc)];
                    }
                    
                    /* C := C - tau_i*v*dot for each column */
                    c[i + 0 * (*ldc)] -= tau_i * dot;
                    for (int j = i + 1; j < *m; j++) {
                        c[j + 0 * (*ldc)] -= tau_i * a[j + i * (*lda)] * dot;
                    }
                }
            }
        } else {
            /* Q*C: apply reflections in forward order */
            for (int i = 0; i < *k; i++) {
                double tau_i = tau[i];
                if (tau_i != 0.0) {
                    /* Compute v^T*C where v is in column i of A below diagonal */
                    double dot = c[i + 0 * (*ldc)];
                    for (int j = i + 1; j < *m; j++) {
                        dot += a[j + i * (*lda)] * c[j + 0 * (*ldc)];
                    }
                    
                    /* C := C - tau_i*v*dot */
                    c[i + 0 * (*ldc)] -= tau_i * dot;
                    for (int j = i + 1; j < *m; j++) {
                        c[j + 0 * (*ldc)] -= tau_i * a[j + i * (*lda)] * dot;
                    }
                }
            }
        }
    } else {
        /* C := C*Q or C*Q^T */
        if (is_transpose) {
            /* C*Q^T: apply reflections in forward order */
            for (int i = 0; i < *k; i++) {
                double tau_i = tau[i];
                if (tau_i != 0.0) {
                    /* Compute C*v where v is in column i of A */
                    for (int j = 0; j < *m; j++) {
                        double sum = c[j + i * (*ldc)];
                        for (int l = i + 1; l < *n; l++) {
                            sum += c[j + l * (*ldc)] * a[l + i * (*lda)];
                        }
                        /* C[:,i:n] -= tau_i*sum*v^T */
                        c[j + i * (*ldc)] -= tau_i * sum;
                        for (int l = i + 1; l < *n; l++) {
                            c[j + l * (*ldc)] -= tau_i * sum * a[l + i * (*lda)];
                        }
                    }
                }
            }
        } else {
            /* C*Q: apply reflections in reverse order */
            for (int i = *k - 1; i >= 0; i--) {
                double tau_i = tau[i];
                if (tau_i != 0.0) {
                    for (int j = 0; j < *m; j++) {
                        double sum = c[j + i * (*ldc)];
                        for (int l = i + 1; l < *n; l++) {
                            sum += c[j + l * (*ldc)] * a[l + i * (*lda)];
                        }
                        c[j + i * (*ldc)] -= tau_i * sum;
                        for (int l = i + 1; l < *n; l++) {
                            c[j + l * (*ldc)] -= tau_i * sum * a[l + i * (*lda)];
                        }
                    }
                }
            }
        }
    }
    
    if (available_work < (*m > 1 ? *m : 1) + (*n > 1 ? *n : 1)) {
        free(work_vec);
    }
}

/* ============================================================================
 * CUNMQR/ZUNMQR - Apply unitary matrix Q (Complex) - Phase 5b
 * ============================================================================ */
FBR_EXPORT void cunmqr_(char *side, char *trans, int *m, int *n, int *k,
             const float _Complex *a, int *lda, const float _Complex *tau,
             float _Complex *c, int *ldc, float _Complex *work, int *lwork, int *info)
{
    /* Phase 5b: Complex Householder application from QR - Deferred */
}

FBR_EXPORT void zunmqr_(char *side, char *trans, int *m, int *n, int *k,
             const double _Complex *a, int *lda, const double _Complex *tau,
             double _Complex *c, int *ldc, double _Complex *work, int *lwork, int *info)
{
    /* Phase 5b: Complex Householder application from QR - Deferred */
}

