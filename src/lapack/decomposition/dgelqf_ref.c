#include "../include/complex_math_builtins.h"
/**
 * DGELQF - LQ factorization of rectangular matrix (double precision)
 * Computes A = L*Q where L is lower trapezoidal and Q is orthogonal
 */
int dgelqf_ref(int m, int n, double *a, int lda, double *tau, double *work, int lwork, int *info) {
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
    
    // LQ factorization: process rows from top to bottom
    for (int i = 0; i < k; i++) {
        // Householder reflection on row i, starting from column i
        double norm = 0.0;
        for (int j = i; j < n; j++) {
            norm = norm + (a[i + (((long)j) * ((long)lda))] * a[i + (((long)j) * ((long)lda))]);
        }
        norm = sqrt(norm);
        
        if (norm == 0.0) {
            tau[i] = 0.0;
        } else {
            double aii = a[i + (((long)i) * ((long)lda))];
            double sign = (aii > 0.0) ? 1.0 : -1.0;
            double alpha = -sign * norm;
            double beta = 1.0 / (aii - alpha);
            
            tau[i] = (alpha - aii) / alpha;
            
            // Normalize Householder vector
            a[i + (((long)i) * ((long)lda))] = alpha;
            for (int j = i + 1; j < n; j++) {
                a[i + (((long)j) * ((long)lda))] = a[i + (((long)j) * ((long)lda))] * beta;
            }
            
            // Apply Householder to remaining rows below row i
            if (i < m - 1) {
                for (int jj = i + 1; jj < m; jj++) {
                    double sum = a[jj + (((long)i) * ((long)lda))];
                    for (int j = i + 1; j < n; j++) {
                        sum = sum + (a[jj + (((long)j) * ((long)lda))] * a[i + (((long)j) * ((long)lda))]);
                    }
                    
                    double factor = tau[i] * sum;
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


