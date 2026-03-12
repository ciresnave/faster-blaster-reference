#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>
#include <stdlib.h>

/**
 * Forward declarations
 */
FBR_EXPORT int dgeqrf_ref(int m, int n, double *a, int lda, double *tau);

FBR_EXPORT void dlarf_ref(char side, char trans, int m, int n,
               const double *v, int incv, double tau,
               double *c, int ldc);

/**
 * DGEQP3 - Compute QR factorization with column pivoting (double precision)
 *
 * Same algorithm as SGEQP3 but for double precision matrices.
 */
FBR_EXPORT int dgeqp3_ref(int m, int n, double *a, int lda,
                int *jpvt, double *tau) {
    
    if (m < 0 || n < 0 || lda < (m > 1 ? m : 1)) { return 1; }
    if (m == 0 || n == 0) { return 0; }
    
    int k = (m < n) ? m : n;
    
    for (int j = 0; j < n; j++) {
        jpvt[j] = j + 1;
    }
    
    double norms_buf[1024];
    double *norms = (n <= 1024) ? norms_buf : (double *)malloc(n * sizeof(double));
    if (norms == NULL) { return -1; }
    
    for (int j = 0; j < n; j++) {
        double norm_sq = 0.0;
        for (int i = 0; i < m; i++) {
            long idx = i + ((((long)j) * ((long)lda)));
            double aij = a[idx];
            norm_sq += aij * aij;
        }
        norms[j] = sqrt(norm_sq);
    }
    
    for (int i = 0; i < k; i++) {
        int pivot_col = i;
        double max_norm = norms[i];
        for (int j = i + 1; j < n; j++) {
            if (norms[j] > max_norm) {
                max_norm = norms[j];
                pivot_col = j;
            }
        }
        
        if (pivot_col != i) {
            for (int row = 0; row < m; row++) {
                long idx_i = row + ((((long)i) * ((long)lda)));
                long idx_p = row + ((((long)pivot_col) * ((long)lda)));
                double tmp = a[idx_i];
                a[idx_i] = a[idx_p];
                a[idx_p] = tmp;
            }
            int tmp_jpvt = jpvt[i];
            jpvt[i] = jpvt[pivot_col];
            jpvt[pivot_col] = tmp_jpvt;
            double tmp_norm = norms[i];
            norms[i] = norms[pivot_col];
            norms[pivot_col] = tmp_norm;
        }
        
        if (i < m) {
            long idx_diag = i + ((((long)i) * ((long)lda)));
            double alpha = a[idx_diag];
            double sigma = 0.0;
            for (int j = i + 1; j < m; j++) {
                long idx = j + ((((long)i) * ((long)lda)));
                double aji = a[idx];
                sigma += aji * aji;
            }
            sigma = sqrt(sigma);
            
            if (sigma == 0.0) {
                tau[i] = 0.0;
            } else {
                double new_alpha;
                if (alpha <= 0.0) {
                    new_alpha = -(sqrt((alpha * alpha) + (sigma * sigma)));
                } else {
                    new_alpha = sqrt((alpha * alpha) + (sigma * sigma));
                }
                tau[i] = (new_alpha - alpha) / new_alpha;
                for (int j = i + 1; j < m; j++) {
                    long idx = j + ((((long)i) * ((long)lda)));
                    a[idx] = a[idx] / new_alpha;
                }
                a[idx_diag] = new_alpha;
            }
        } else {
            tau[i] = 0.0;
        }
        
        if ((i < n - 1) && (tau[i] != 0.0)) {
            long idx_diag = i + ((((long)i) * ((long)lda)));
            dlarf_ref('L', 'N', (m - i), (n - i - 1),
                     &a[idx_diag], 1, tau[i],
                     &a[idx_diag + ((long)lda)], lda);
        }
        
        if (i < n - 1) {
            for (int j = i + 1; j < n; j++) {
                double norm_sq = 0.0;
                for (int l = i + 1; l < m; l++) {
                    long idx = l + ((((long)j) * ((long)lda)));
                    double alj = a[idx];
                    norm_sq += alj * alj;
                }
                norms[j] = sqrt(norm_sq);
            }
        }
    }
    
    if (norms != norms_buf) { free(norms); }
    return 0;
}
