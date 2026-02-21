#include "../include/complex_math_builtins.h"
/**
 * DSYTRS - Solve symmetric matrix system A*X=B (double precision)
 * Assumes A is symmetric and has been factorized via DGETRF or DSYTRF
 */
int dsytrs_ref(const char *uplo, int n, int nrhs, const double *a, int lda, const int *ipiv, double *b, int ldb, int *info) {
    if (n < 0) {
        *info = -2;
        return -2;
    }
    if (nrhs < 0) {
        *info = -3;
        return -3;
    }
    if (lda < ((n > 1) ? n : 1)) {
        *info = -5;
        return -5;
    }
    if (ldb < ((n > 1) ? n : 1)) {
        *info = -8;
        return -8;
    }
    
    *info = 0;
    
    // For upper triangular factorization
    if (*uplo == 'U') {
        // Forward elimination: solve D*L^T*X = B using L^T from DSYTRF
        for (int col = 0; col < nrhs; col++) {
            // Solve L^T*Y = B(col) using unit lower triangular from stored factorization
            for (int i = 1; i < n; i++) {
                double sum = b[i + (((long)col) * ((long)ldb))];
                for (int k = 0; k < i; k++) {
                    sum = sum - (a[k + (((long)i) * ((long)lda))] * b[k + (((long)col) * ((long)ldb))]);
                }
                b[i + (((long)col) * ((long)ldb))] = sum;
            }
            
            // Solve D*Z = Y where D is from diagonal pivots
            for (int i = 0; i < n; i++) {
                double diag = a[i + (((long)i) * ((long)lda))];
                if (diag == 0.0) {
                    *info = i + 1;
                    return i + 1;
                }
                b[i + (((long)col) * ((long)ldb))] = b[i + (((long)col) * ((long)ldb))] / diag;
            }
            
            // Solve L*X = Z backward substitution
            for (int i = n - 2; i >= 0; i--) {
                double sum = b[i + (((long)col) * ((long)ldb))];
                for (int k = i + 1; k < n; k++) {
                    sum = sum - (a[i + (((long)k) * ((long)lda))] * b[k + (((long)col) * ((long)ldb))]);
                }
                b[i + (((long)col) * ((long)ldb))] = sum;
            }
        }
    } else {
        // For lower triangular storage
        for (int col = 0; col < nrhs; col++) {
            // Solve L*Y = B using unit lower triangular from stored factorization
            for (int i = 1; i < n; i++) {
                double sum = b[i + (((long)col) * ((long)ldb))];
                for (int k = 0; k < i; k++) {
                    sum = sum - (a[i + (((long)k) * ((long)lda))] * b[k + (((long)col) * ((long)ldb))]);
                }
                b[i + (((long)col) * ((long)ldb))] = sum;
            }
            
            // Solve D*Z = Y where D is from diagonal pivots
            for (int i = 0; i < n; i++) {
                double diag = a[i + (((long)i) * ((long)lda))];
                if (diag == 0.0) {
                    *info = i + 1;
                    return i + 1;
                }
                b[i + (((long)col) * ((long)ldb))] = b[i + (((long)col) * ((long)ldb))] / diag;
            }
            
            // Solve L^T*X = Z backward substitution
            for (int i = n - 2; i >= 0; i--) {
                double sum = b[i + (((long)col) * ((long)ldb))];
                for (int k = i + 1; k < n; k++) {
                    sum = sum - (a[k + (((long)i) * ((long)lda))] * b[k + (((long)col) * ((long)ldb))]);
                }
                b[i + (((long)col) * ((long)ldb))] = sum;
            }
        }
    }
    
    return 0;
}


