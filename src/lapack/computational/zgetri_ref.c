#include <stddef.h>
#include <fbr_export.h>
#include <stdint.h>
#include "../../../include/complex_math_builtins.h"

/**
 * ZGETRI - Compute inverse of an LU-factorized matrix (complex double precision)
 *
 * Computes the inverse of a matrix A using the LU factorization computed by ZGETRF.
 * Given PA = LU, computes A^-1 = U^-1 L^-1 P^T where P is permutation matrix.
 */
FBR_EXPORT int zgetri_ref(int n, double _Complex *a, int lda, const int *ipiv) {
    
    if (n < 0 || lda < (n > 1 ? n : 1)) { return 1; }
    if (n == 0) { return 0; }
    
    int info = 0;
    
    /* Invert U (upper triangular) in-place */
    for (int j = n - 1; j >= 0; j--) {
        long idx_diag = ((long)j) + (((long)j) * ((long)lda));
        double _Complex diag_val = a[idx_diag];
        double diag_re = (__real__ diag_val);
        double diag_im = (__imag__ diag_val);
        double diag_mag_sq = (diag_re * diag_re) + (diag_im * diag_im);
        
        if (diag_mag_sq == 0.0) {
            info = j + 1;
            return info;
        }
        
        /* Compute 1/diag_val */
        double _Complex inv;
        (__real__ inv) = diag_re / diag_mag_sq;
        (__imag__ inv) = -(diag_im) / diag_mag_sq;
        a[idx_diag] = inv;
        
        /* neg_inv = -1/diag_val */
        double _Complex neg_inv;
        (__real__ neg_inv) = -((__real__ inv));
        (__imag__ neg_inv) = -((__imag__ inv));
        
        /* Update column j above diagonal */
        for (int i = 0; i < j; i++) {
            long idx = ((long)i) + (((long)j) * ((long)lda));
            double aij_re = (__real__ a[idx]);
            double aij_im = (__imag__ a[idx]);
            double inv_re = (__real__ neg_inv);
            double inv_im = (__imag__ neg_inv);
            (__real__ a[idx]) = (aij_re * inv_re) - (aij_im * inv_im);
            (__imag__ a[idx]) = (aij_re * inv_im) + (aij_im * inv_re);
        }
        
        /* Update A[0:j, 0:j] */
        for (int k = 0; k < j; k++) {
            double _Complex akj = a[((long)k) + (((long)j) * ((long)lda))];
            for (int i = 0; i < j; i++) {
                long idx_ij = ((long)i) + (((long)j) * ((long)lda));
                long idx_ik = ((long)i) + (((long)k) * ((long)lda));
                double aij_re = (__real__ a[idx_ij]);
                double aij_im = (__imag__ a[idx_ij]);
                double akj_re = (__real__ akj);
                double akj_im = (__imag__ akj);
                double prod_re = (aij_re * akj_re) - (aij_im * akj_im);
                double prod_im = (aij_re * akj_im) + (aij_im * akj_re);
                (__real__ a[idx_ik]) = (__real__ a[idx_ik]) + prod_re;
                (__imag__ a[idx_ik]) = (__imag__ a[idx_ik]) + prod_im;
            }
        }
    }
    
    /* Apply pivots in reverse order */
    for (int j = n - 1; j >= 0; j--) {
        int pivot = ipiv[j] - 1;
        
        if (pivot != j) {
            for (int i = 0; i < n; i++) {
                long idx_ij = ((long)i) + (((long)j) * ((long)lda));
                long idx_ip = ((long)i) + (((long)pivot) * ((long)lda));
                double _Complex tmp = a[idx_ij];
                a[idx_ij] = a[idx_ip];
                a[idx_ip] = tmp;
            }
        }
    }
    
    return info;
}

