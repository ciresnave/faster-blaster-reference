#include <stddef.h>
#include <fbr_export.h>
#include <stdint.h>
#include "../../../include/complex_math_builtins.h"

/**
 * CGETRF - Compute LU factorization (complex single precision)
 *
 * Computes an LU factorization of a general m-by-n complex matrix A using partial pivoting:
 *   A = P*L*U
 * where:
 *   P is a permutation matrix
 *   L is lower triangular with 1s on diagonal
 *   U is upper triangular
 *
 * The factorization is stored in-place in A, with L below the diagonal and U on/above.
 * Pivot indices are stored in ipiv array.
 *
 * Algorithm: Partial pivoting LU decomposition
 *  For k = 0 to min(m,n)-1:
 *    1. Find pivot (max abs element in column k from row k to m-1)
 *    2. Swap rows k and pivot_row
 *    3. Compute multipliers L[i,k] = A[i,k] / A[k,k]
 *    4. Update trailing submatrix using rank-1 update
 */
FBR_EXPORT int cgetrf_ref(int m, int n, float _Complex *a, int lda, int *ipiv) {
    
    if (m < 0 || n < 0 || lda < (n > 1 ? n : 1)) {
        return 1;  /* Invalid dimensions */
    }
    
    if (m == 0 || n == 0) {
        return 0;  /* Nothing to compute */
    }
    
    int info = 0;  /* 0 = success, >0 = singular at column k */
    int k = (m < n) ? m : n;
    
    for (int i = 0; i < k; i++) {
        /* Find pivot: max abs (magnitude) element in A[i:m, i] — row-major: a[row,col] = a[row*lda+col] */
        long idx_diag = (((long)i) * ((long)lda)) + ((long)i);  /* a[i,i] */
        int pivot_row = i;
        float pivot_val = sqrtf(((__real__ a[idx_diag]) * (__real__ a[idx_diag])) + 
                                ((__imag__ a[idx_diag]) * (__imag__ a[idx_diag])));
        
        for (int j = i + 1; j < m; j++) {
            long idx_below = (((long)j) * ((long)lda)) + ((long)i);  /* a[j,i] */
            float abs_val = sqrtf(((__real__ a[idx_below]) * (__real__ a[idx_below])) + 
                                   ((__imag__ a[idx_below]) * (__imag__ a[idx_below])));
            if (abs_val > pivot_val) {
                pivot_val = abs_val;
                pivot_row = j;
            }
        }
        
        /* Store pivot index (1-indexed for LAPACK convention) */
        ipiv[i] = pivot_row + 1;
        
        /* Swap rows i and pivot_row if needed */
        if (pivot_row != i) {
            for (int j = 0; j < n; j++) {
                long idx_i = (((long)i)         * ((long)lda)) + ((long)j);  /* a[i,j] */
                long idx_p = (((long)pivot_row) * ((long)lda)) + ((long)j);  /* a[pivot_row,j] */
                float _Complex tmp = a[idx_i];
                a[idx_i] = a[idx_p];
                a[idx_p] = tmp;
            }
        }
        
        /* Check for zero pivot — test the actual diagonal element directly to
         * avoid false positives from magnitude underflow: for scale ~1e-30 F32
         * values, re*re underflows to 0.0F before sqrtf(), giving pivot_val == 0
         * even though the element is nonzero.  Match sgetrf_ref behaviour. */
        if (__real__ a[idx_diag] == 0.0F && __imag__ a[idx_diag] == 0.0F) {
            if (info == 0) {
                info = i + 1;  /* Record first singular column */
            }
            continue;
        }
        
        /* Compute multipliers L[i+1:m, i] = A[i+1:m, i] / A[i, i]
         * Use Kahan-style robust complex inversion to avoid underflow from
         * squaring: if |re| >= |im|, t=im/re, inv = (1 - t*j) / (re*(1+t^2))
         * else t=re/im, inv = (t - j) / (im*(1+t^2)).  No squaring of small
         * values; intermediate results stay representable as float32. */
        float _Complex pivot_inv;
        float _Complex diag = a[idx_diag];
        float dr = __real__ diag, di = __imag__ diag;
        if (fabsf(dr) >= fabsf(di)) {
            float t = di / dr;
            float s = 1.0F / (dr * (1.0F + t * t));
            __real__ pivot_inv =  s;
            __imag__ pivot_inv = -t * s;
        } else {
            float t = dr / di;
            float s = 1.0F / (di * (1.0F + t * t));
            __real__ pivot_inv =  t * s;
            __imag__ pivot_inv = -s;
        }
        
        for (int j = i + 1; j < m; j++) {
            long idx = (((long)j) * ((long)lda)) + ((long)i);  /* a[j,i] */
            float _Complex prod;
            float lij_re = (__real__ a[idx]);
            float lij_im = (__imag__ a[idx]);
            float inv_re = (__real__ pivot_inv);
            float inv_im = (__imag__ pivot_inv);
            (__real__ prod) = (lij_re * inv_re) - (lij_im * inv_im);
            (__imag__ prod) = (lij_re * inv_im) + (lij_im * inv_re);
            a[idx] = prod;
        }
        
        /* Update trailing submatrix A[i+1:m, i+1:n] -= L[i+1:m, i] * U[i, i+1:n] */
        for (int j = i + 1; j < n; j++) {
            float _Complex u_ij = a[(((long)i) * ((long)lda)) + ((long)j)];  /* a[i,j] */
            for (int row = i + 1; row < m; row++) {
                long idx_a = (((long)row) * ((long)lda)) + ((long)j);  /* a[row,j] */
                long idx_l = (((long)row) * ((long)lda)) + ((long)i);  /* a[row,i] */
                
                float lij_re = (__real__ a[idx_l]);
                float lij_im = (__imag__ a[idx_l]);
                float u_re = (__real__ u_ij);
                float u_im = (__imag__ u_ij);
                float prod_re = (lij_re * u_re) - (lij_im * u_im);
                float prod_im = (lij_re * u_im) + (lij_im * u_re);
                
                (__real__ a[idx_a]) = (__real__ a[idx_a]) - prod_re;
                (__imag__ a[idx_a]) = (__imag__ a[idx_a]) - prod_im;
            }
        }
    }
    
    return info;
}

