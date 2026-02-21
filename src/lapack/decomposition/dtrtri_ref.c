#include "../include/complex_math_builtins.h"
/**
 * DTRTRI - Compute inverse of triangular matrix (double precision)
 */
int dtrtri_ref(const char *uplo, const char *diag, int n, double *a, int lda) {
    if (n < 0) return -3;
    if (lda < ((n > 1) ? n : 1)) return -5;
    
    if (*diag == 'N') {
        for (int i = 0; i < n; i++) {
            if (a[i + (((long)i) * ((long)lda))] == 0.0) {
                return i + 1;
            }
        }
    }
    
    if (*uplo == 'U') {
        for (int j = n - 1; j >= 0; j--) {
            double ajj = a[j + (((long)j) * ((long)lda))];
            
            if (*diag == 'N') {
                a[j + (((long)j) * ((long)lda))] = 1.0 / ajj;
            } else {
                a[j + (((long)j) * ((long)lda))] = 1.0;
            }
            
            for (int i = 0; i < j; i++) {
                double sum = 0.0;
                for (int k = i + 1; k <= j; k++) {
                    sum = sum + (a[i + (((long)k) * ((long)lda))] * a[k + (((long)j) * ((long)lda))]);
                }
                a[i + (((long)j) * ((long)lda))] = -sum / ajj;
            }
        }
    } else {
        for (int j = 0; j < n; j++) {
            double ajj = a[j + (((long)j) * ((long)lda))];
            
            if (*diag == 'N') {
                a[j + (((long)j) * ((long)lda))] = 1.0 / ajj;
            } else {
                a[j + (((long)j) * ((long)lda))] = 1.0;
            }
            
            for (int i = j + 1; i < n; i++) {
                double sum = 0.0;
                for (int k = j; k < i; k++) {
                    sum = sum + (a[i + (((long)k) * ((long)lda))] * a[k + (((long)j) * ((long)lda))]);
                }
                a[i + (((long)j) * ((long)lda))] = -sum / ajj;
            }
        }
    }
    
    return 0;
}


