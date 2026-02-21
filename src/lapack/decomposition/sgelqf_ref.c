#include "../include/complex_math_builtins.h"
/**
 * SGELQF - LQ factorization of rectangular matrix (single precision)
 * Computes A = L*Q where L is lower trapezoidal and Q is orthogonal
 */
int sgelqf_ref(int m, int n, float *a, int lda, float *tau, float *work, int lwork, int *info) {
    if (m < 0) {
        *info = -1;
        return -1;
    }
    if (n < 0) {
        *info = -2;
        return -2;
    }
    if (lda < ((m > 1) ? m : 1)) {
        *info = -4;
        return -4;
    }
    
    *info = 0;
    int k = ((m < n) ? m : n);
    
    // LQ factorization: process rows from bottom to top
    for (int i = 0; i < k; i++) {
        // House holder reflection on row i, starting from column i
        float norm = 0.0f;
        for (int j = i; j < n; j++) {
            norm = norm + (a[i + (((long)j) * ((long)lda))] * a[i + (((long)j) * ((long)lda))]);
        }
        norm = sqrtf(norm);
        
        if (norm == 0.0f) {
            tau[i] = 0.0f;
        } else {
            float aii = a[i + (((long)i) * ((long)lda))];
            float sign = (aii > 0.0f) ? 1.0f : -1.0f;
            float alpha = -sign * norm;
            float beta = 1.0f / (aii - alpha);
            
            tau[i] = (alpha - aii) / alpha;
            
            // Normalize Hauseholder vector
            a[i + (((long)i) * ((long)lda))] = alpha;
            for (int j = i + 1; j < n; j++) {
                a[i + (((long)j) * ((long)lda))] = a[i + (((long)j) * ((long)lda))] * beta;
            }
            
            // Apply Householder to remaining rows below row i
            if (i < m - 1) {
                for (int jj = i + 1; jj < m; jj++) {
                    float sum = a[jj + (((long)i) * ((long)lda))];
                    for (int j = i + 1; j < n; j++) {
                        sum = sum + (a[jj + (((long)j) * ((long)lda))] * a[i + (((long)j) * ((long)lda))]);
                    }
                    
                    float factor = tau[i] * sum;
                    a[jj + (((long)i) * ((long)lda))] = a[jj + (((long)i) * ((long)lda))] - factor;
                    for (int j = i + 1; j < n; j++) {
                        a[jj + (((long)j) * ((long)lda))] = a[jj + (((long)j) * ((long)lda))] - (factor * a[i + (((long)j) * ((long)lda))]);
                    }
                }
            }
        }
    }
    
    return 0;
}


