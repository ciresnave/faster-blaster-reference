#include "../include/complex_math_builtins.h"
/**
 * DGETRS - Solve linear system using LU factorization (double precision)
 *
 * Solves a system of linear equations A*X = B using the LU factorization
 * computed by DGETRF. Given PA = LU, solves A*X = B or A^T*X = B.
 */
int dgetrs_ref(char trans, int n, int nrhs, const double *a, int lda,
               const int *ipiv, double *b, int ldb) {
    
    if (n < 0 || nrhs < 0 || lda < (n > 1 ? n : 1) || ldb < (n > 1 ? n : 1)) {
        return 1;
    }
    
    if (n == 0 || nrhs == 0) { return 0; }
    
    if (trans == 'N') {
        /* Solve A*X = B */
        
        /* Apply permutation P to B */
        for (int i = 0; i < n; i++) {
            int pivot = ipiv[i] - 1;
            if (pivot != i) {
                for (int j = 0; j < nrhs; j++) {
                    long idx_i = ((long)i) + (((long)j) * ((long)ldb));
                    long idx_p = ((long)pivot) + (((long)j) * ((long)ldb));
                    double tmp = b[idx_i];
                    b[idx_i] = b[idx_p];
                    b[idx_p] = tmp;
                }
            }
        }
        
        /* Solve L*Y = B using forward substitution */
        for (int j = 0; j < nrhs; j++) {
            for (int i = 1; i < n; i++) {
                double sum = b[((long)i) + (((long)j) * ((long)ldb))];
                for (int k = 0; k < i; k++) {
                    long idx_ik = ((long)i) + (((long)k) * ((long)lda));
                    long idx_kj = ((long)k) + (((long)j) * ((long)ldb));
                    sum = sum - (a[idx_ik] * b[idx_kj]);
                }
                b[((long)i) + (((long)j) * ((long)ldb))] = sum;
            }
        }
        
        /* Solve U*X = Y using back substitution */
        for (int j = 0; j < nrhs; j++) {
            for (int i = n - 1; i >= 0; i--) {
                double sum = b[((long)i) + (((long)j) * ((long)ldb))];
                long idx_diag = ((long)i) + (((long)i) * ((long)lda));
                for (int k = i + 1; k < n; k++) {
                    long idx_ik = ((long)i) + (((long)k) * ((long)lda));
                    long idx_kj = ((long)k) + (((long)j) * ((long)ldb));
                    sum = sum - (a[idx_ik] * b[idx_kj]);
                }
                b[((long)i) + (((long)j) * ((long)ldb))] = sum / a[idx_diag];
            }
        }
        
    } else if (trans == 'T') {
        /* Solve A^T*X = B */
        
        for (int j = 0; j < nrhs; j++) {
            for (int i = 0; i < n; i++) {
                double sum = b[((long)i) + (((long)j) * ((long)ldb))];
                for (int k = 0; k < i; k++) {
                    long idx_ki = ((long)k) + (((long)i) * ((long)lda));
                    long idx_kj = ((long)k) + (((long)j) * ((long)ldb));
                    sum = sum - (a[idx_ki] * b[idx_kj]);
                }
                long idx_diag = ((long)i) + (((long)i) * ((long)lda));
                b[((long)i) + (((long)j) * ((long)ldb))] = sum / a[idx_diag];
            }
        }
        
        for (int j = 0; j < nrhs; j++) {
            for (int i = n - 1; i >= 1; i--) {
                double sum = b[((long)i) + (((long)j) * ((long)ldb))];
                for (int k = i + 1; k < n; k++) {
                    long idx_ik = ((long)i) + (((long)k) * ((long)lda));
                    long idx_kj = ((long)k) + (((long)j) * ((long)ldb));
                    sum = sum - (a[idx_ik] * b[idx_kj]);
                }
                b[((long)i) + (((long)j) * ((long)ldb))] = sum;
            }
        }
        
        for (int i = n - 1; i >= 0; i--) {
            int pivot = ipiv[i] - 1;
            if (pivot != i) {
                for (int j = 0; j < nrhs; j++) {
                    long idx_i = ((long)i) + (((long)j) * ((long)ldb));
                    long idx_p = ((long)pivot) + (((long)j) * ((long)ldb));
                    double tmp = b[idx_i];
                    b[idx_i] = b[idx_p];
                    b[idx_p] = tmp;
                }
            }
        }
    }
    
    return 0;
}


