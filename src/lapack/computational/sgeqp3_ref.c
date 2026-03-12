#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>
#include <stdlib.h>


/**
 * Forward declarations of GEQRF and LARF
 */
FBR_EXPORT int sgeqrf_ref(int m, int n, float *a, int lda, float *tau);

FBR_EXPORT void slarf_ref(char side, char trans, int m, int n,
               const float *v, int incv, float tau,
               float *c, int ldc);

/**
 * SGEQP3 - Compute QR factorization with column pivoting (single precision)
 *
 * Computes a QR factorization with column pivoting of an m-by-n matrix A:
 *   A * P = Q * R
 * where:
 *   Q is an orthogonal m-by-min(m,n) matrix
 *   R is min(m,n)-by-n upper triangular
 *   P is an n-by-n permutation matrix
 *
 * The column permutation P is stored in the array jpvt (1-indexed).
 *
 * Algorithm:
 * 1. Initialize jpvt as pivot indices [1, 2, ..., n]
 * 2. Compute column norms
 * 3. For each QR step:
 *    - Find column with largest norm (pivot selection)
 *    - Swap that column to current position
 *    - Compute Householder reflection
 *    - Apply to remaining columns
 *    - Update norms
 */
FBR_EXPORT int sgeqp3_ref(int m, int n, float *a, int lda,
                int *jpvt, float *tau) {
    
    if (m < 0 || n < 0 || lda < (m > 1 ? m : 1)) { return 1; }
    if (m == 0 || n == 0) { return 0; }
    
    int k = (m < n) ? m : n;
    
    /* Initialize jpvt array as identity: jpvt[j] = j+1 (1-indexed) */
    for (int j = 0; j < n; j++) {
        jpvt[j] = j + 1;
    }
    
    /* Compute initial column norms (stack-based, upper bound n) */
    float norms_buf[1024];
    float *norms = (n <= 1024) ? norms_buf : (float *)malloc(n * sizeof(float));
    if (norms == NULL) { return -1; }
    
    for (int j = 0; j < n; j++) {
        float norm_sq = 0.0F;
        for (int i = 0; i < m; i++) {
            long idx = i + ((((long)j) * ((long)lda)));
            float aij = a[idx];
            norm_sq += aij * aij;
        }
        norms[j] = sqrtf(norm_sq);
    }
    
    /* QR factorization with column pivoting */
    for (int i = 0; i < k; i++) {
        /* Find column i:n-1 with maximum norm */
        int pivot_col = i;
        float max_norm = norms[i];
        for (int j = i + 1; j < n; j++) {
            if (norms[j] > max_norm) {
                max_norm = norms[j];
                pivot_col = j;
            }
        }
        
        /* Swap columns i and pivot_col if needed */
        if (pivot_col != i) {
            /* Swap in A */
            for (int row = 0; row < m; row++) {
                long idx_i = row + ((((long)i) * ((long)lda)));
                long idx_p = row + ((((long)pivot_col) * ((long)lda)));
                float tmp = a[idx_i];
                a[idx_i] = a[idx_p];
                a[idx_p] = tmp;
            }
            /* Swap in jpvt */
            int tmp_jpvt = jpvt[i];
            jpvt[i] = jpvt[pivot_col];
            jpvt[pivot_col] = tmp_jpvt;
            /* Swap norms */
            float tmp_norm = norms[i];
            norms[i] = norms[pivot_col];
            norms[pivot_col] = tmp_norm;
        }
        
        /* Compute Householder reflection for column i using Householder algorithm */
        if (i < m) {
            long idx_diag = i + ((((long)i) * ((long)lda)));
            float alpha = a[idx_diag];
            float sigma = 0.0F;
            for (int j = i + 1; j < m; j++) {
                long idx = j + ((((long)i) * ((long)lda)));
                float aji = a[idx];
                sigma += aji * aji;
            }
            sigma = sqrtf(sigma);
            
            /* Compute reflection sign and magnitude */
            if (sigma == 0.0F) {
                tau[i] = 0.0F;
            } else {
                float new_alpha;
                if (alpha <= 0.0F) {
                    new_alpha = -(sqrtf((alpha * alpha) + (sigma * sigma)));
                } else {
                    new_alpha = sqrtf((alpha * alpha) + (sigma * sigma));
                }
                tau[i] = (new_alpha - alpha) / new_alpha;
                for (int j = i + 1; j < m; j++) {
                    long idx = j + ((((long)i) * ((long)lda)));
                    a[idx] = a[idx] / new_alpha;
                }
                a[idx_diag] = new_alpha;
            }
        } else {
            tau[i] = 0.0F;
        }
        
        /* Apply Householder to remaining columns i+1:n-1 */
        if ((i < n - 1) && (tau[i] != 0.0F)) {
            long idx_diag = i + ((((long)i) * ((long)lda)));
            slarf_ref('L', 'N', (m - i), (n - i - 1),
                     &a[idx_diag], 1, tau[i],
                     &a[idx_diag + ((long)lda)], lda);
        }
        
        /* Update column norms for next iteration */
        if (i < n - 1) {
            for (int j = i + 1; j < n; j++) {
                float norm_sq = 0.0F;
                for (int l = i + 1; l < m; l++) {
                    long idx = l + ((((long)j) * ((long)lda)));
                    float alj = a[idx];
                    norm_sq += alj * alj;
                }
                norms[j] = sqrtf(norm_sq);
            }
        }
    }
    
    if (norms != norms_buf) { free(norms); }
    return 0;
}
