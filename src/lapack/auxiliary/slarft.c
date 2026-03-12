#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/**
 * SLARFT - Form triangular factor T of a block reflector (single precision)
 *
 * Computes a triangular matrix T such that H = I - V*T*V^T applies
 * the block Householder transformation represented by the vectors in V
 * and the scalar factors in tau.
 *
 * This is used in QR factorization to apply multiple Householder reflections
 * efficiently via the block operation: C := H*C = (I - V*T*V^T)*C
 */
FBR_EXPORT void slarft_ref(char direct, char storev, int n, int k, const float *v, int ldv,
                const float *tau, float *t, int ldt) {
    
    if (n <= 0 || k <= 0) {
        return;
    }
    
    int forward = (direct == 'F' || direct == 'f');
    int columnwise = (storev == 'C' || storev == 'c');
    
    /* Initialize T to zero */
    for (int j = 0; j < k; j++) {
        for (int i = 0; i < k; i++) {
            t[((long)i) + ((long)j * (long)ldt)] = 0.0F;
        }
    }
    
    if (forward) {
        /* Forward direction: build T column by column */
        for (int i = 0; i < k; i++) {
            if (tau[i] == 0.0F) {
                continue;
            }
            
            /* T(i,i) = tau(i) */
            long diag_idx = ((long)i) + (((long)i) * ((long)ldt));
            t[diag_idx] = tau[i];
            
            if (i > 0) {
                /* Compute T(0:i-1, i) = -tau(i) * V^T * V(:,i) * T(0:i-1, 0:i-1) */
                /* First compute w = V^T(0:i-1, i+1:n) * V(i+1:n, i) */
                for (int j = 0; j < i; j++) {
                    float sum = 0.0F;
                    
                    if (columnwise) {
                        /* V is stored in columns */
                        for (int l = i; l < n; l++) {
                            sum += v[((long)l) + ((long)j * (long)ldv)] * v[((long)l) + ((long)i * (long)ldv)];
                        }
                    } else {
                        /* V is stored in rows */
                        for (int l = i; l < n; l++) {
                            sum += v[((long)j) + ((long)l * (long)ldv)] * v[((long)i) + ((long)l * (long)ldv)];
                        }
                    }
                    
                    /* Compute contribution: -tau(i) * sum * T(j, 0:j) */
                    float tmp = -tau[i] * sum;
                    
                    /* T(j,i) += tmp * T(j,j) + ... */
                    for (int l = 0; l <= j; l++) {
                        t[((long)j) + ((long)i * (long)ldt)] += t[((long)l) + ((long)j * (long)ldt)] * tmp;
                    }
                }
            }
        }
    } else {
        /* Backward direction: build T from bottom to top */
        for (int i = k - 1; i >= 0; i--) {
            if (tau[i] == 0.0F) {
                continue;
            }
            
            /* T(i,i) = tau(i) */
            t[((long)i) + ((long)i * (long)ldt)] = tau[i];
            
            if (i < k - 1) {
                /* Compute T(i+1:k-1, i) similarly */
                for (int j = i + 1; j < k; j++) {
                    float sum = 0.0F;
                    
                    if (columnwise) {
                        /* V is stored in columns */
                        for (int l = 0; l <= i; l++) {
                            sum += v[((long)l) + ((long)j * (long)ldv)] * v[((long)l) + ((long)i * (long)ldv)];
                        }
                    } else {
                        /* V is stored in rows */
                        for (int l = 0; l <= i; l++) {
                            sum += v[((long)j) + ((long)l * (long)ldv)] * v[((long)i) + ((long)l * (long)ldv)];
                        }
                    }
                    
                    float tmp = -tau[i] * sum;
                    for (int l = j; l < k; l++) {
                        t[((long)j) + ((long)i * (long)ldt)] += t[((long)l) + ((long)j * (long)ldt)] * tmp;
                    }
                }
            }
        }
    }
}


