#include "../include/complex_math_builtins.h"
/**
 * DORMQR - Apply orthogonal matrix Q from QR factorization (double precision)
 * Computes C := Q*C or C^T*C or C*Q or C*Q^T
 */
int dormqr_ref(const char *side, const char *trans, int m, int n, int k, 
               const double *a, int lda, const double *tau, double *c, int ldc, 
               double *work, int lwork, int *info) {
    if (m < 0) {
        *info = -3;
        return -3;
    }
    if (n < 0) {
        *info = -4;
        return -4;
    }
    if (k < 0) {
        *info = -5;
        return -5;
    }
    if (lda < ((k > 1) ? k : 1)) {
        *info = -7;
        return -7;
    }
    if (ldc < ((m > 1) ? m : 1)) {
        *info = -10;
        return -10;
    }
    
    *info = 0;
    
    // Apply Q from left side
    if (*side == 'L') {
        if (*trans == 'N') {
            // C := Q*C (Q stored in A with Householder vectors)
            for (int i = k - 1; i >= 0; i--) {
                double tau_i = tau[i];
                
                if (tau_i != 0.0) {
                    // Apply Householder H_i = I - tau_i * v * v^T
                    // where v is the i-th column of A starting from row i
                    for (int j = 0; j < n; j++) {
                        double sum = c[i + (((long)j) * ((long)ldc))];
                        for (int ii = i + 1; ii < m; ii++) {
                            sum = sum + (a[ii + (((long)i) * ((long)lda))] * c[ii + (((long)j) * ((long)ldc))]);
                        }
                        
                        double factor = tau_i * sum;
                        c[i + (((long)j) * ((long)ldc))] = c[i + (((long)j) * ((long)ldc))] - factor;
                        for (int ii = i + 1; ii < m; ii++) {
                            c[ii + (((long)j) * ((long)ldc))] = c[ii + (((long)j) * ((long)ldc))] - 
                                (factor * a[ii + (((long)i) * ((long)lda))]);
                        }
                    }
                }
            }
        } else {
            // C := Q^T*C (apply transpose)
            for (int i = 0; i < k; i++) {
                double tau_i = tau[i];
                
                if (tau_i != 0.0) {
                    for (int j = 0; j < n; j++) {
                        double sum = c[i + (((long)j) * ((long)ldc))];
                        for (int ii = i + 1; ii < m; ii++) {
                            sum = sum + (a[ii + (((long)i) * ((long)lda))] * c[ii + (((long)j) * ((long)ldc))]);
                        }
                        
                        double factor = tau_i * sum;
                        c[i + (((long)j) * ((long)ldc))] = c[i + (((long)j) * ((long)ldc))] - factor;
                        for (int ii = i + 1; ii < m; ii++) {
                            c[ii + (((long)j) * ((long)ldc))] = c[ii + (((long)j) * ((long)ldc))] - 
                                (factor * a[ii + (((long)i) * ((long)lda))]);
                        }
                    }
                }
            }
        }
    } else {
        // Apply Q from right side
        if (*trans == 'N') {
            // C := C*Q
            for (int i = 0; i < k; i++) {
                double tau_i = tau[i];
                
                if (tau_i != 0.0) {
                    for (int j = 0; j < m; j++) {
                        double sum = c[j + (((long)i) * ((long)ldc))];
                        for (int jj = i + 1; jj < n; jj++) {
                            sum = sum + (c[j + (((long)jj) * ((long)ldc))] * a[jj + (((long)i) * ((long)lda))]);
                        }
                        
                        double factor = tau_i * sum;
                        c[j + (((long)i) * ((long)ldc))] = c[j + (((long)i) * ((long)ldc))] - factor;
                        for (int jj = i + 1; jj < n; jj++) {
                            c[j + (((long)jj) * ((long)ldc))] = c[j + (((long)jj) * ((long)ldc))] - 
                                (factor * a[jj + (((long)i) * ((long)lda))]);
                        }
                    }
                }
            }
        } else {
            // C := C*Q^T
            for (int i = k - 1; i >= 0; i--) {
                double tau_i = tau[i];
                
                if (tau_i != 0.0) {
                    for (int j = 0; j < m; j++) {
                        double sum = c[j + (((long)i) * ((long)ldc))];
                        for (int jj = i + 1; jj < n; jj++) {
                            sum = sum + (c[j + (((long)jj) * ((long)ldc))] * a[jj + (((long)i) * ((long)lda))]);
                        }
                        
                        double factor = tau_i * sum;
                        c[j + (((long)i) * ((long)ldc))] = c[j + (((long)i) * ((long)ldc))] - factor;
                        for (int jj = i + 1; jj < n; jj++) {
                            c[j + (((long)jj) * ((long)ldc))] = c[j + (((long)jj) * ((long)ldc))] - 
                                (factor * a[jj + (((long)i) * ((long)lda))]);
                        }
                    }
                }
            }
        }
    }
    
    return 0;
}


