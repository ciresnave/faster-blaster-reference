#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>

/**
 * CPOTRI - Compute matrix inverse from Cholesky factorization (single complex)
 *
 * Computes A^(-1) using Cholesky factorization A = L*L^H
 * L is assumed to be in lower triangular part of input matrix
 *
 * Parameters:
 *  uplo  - 'L' for lower, 'U' for upper
 *  n     - Order of matrix A
 *  a     - Cholesky factor (L or U), dimension (lda, n)
 *  lda   - Leading dimension of A
 *
 * Returns:
 *  0 on success
 *  k > 0 if A is singular
 */
FBR_EXPORT int cpotri_ref(char uplo, int n, float _Complex *a, int lda) {
    if (uplo != 'L' && uplo != 'U') {
        return -1;
    }
    
    if (n < 0) {
        return -2;
    }
    
    if (lda < ((n > 1) ? n : 1)) {
        return -4;
    }
    
    if (n == 0) {
        return 0;
    }
    
    if (uplo == 'L') {
        // Invert lower triangular L in-place
        for (int j = 0; j < n; j++) {
            float _Complex ljj = a[j + (((long)j) * ((long)lda))];
            float mag_sq = ((__real__ ljj) * (__real__ ljj)) + ((__imag__ ljj) * (__imag__ ljj));
            
            if (mag_sq == 0.0F) {
                return j + 1;  // Singular matrix
            }
            
            // L[j,j] = 1 / L[j,j] via conjugate division
            (__real__ a[j + (((long)j) * ((long)lda))]) = (__real__ ljj) / mag_sq;
            (__imag__ a[j + (((long)j) * ((long)lda))]) = -((__imag__ ljj) / mag_sq);
            
            // Update A[i,j] for i > j
            for (int i = j + 1; i < n; i++) {
                float _Complex aij = a[i + (((long)j) * ((long)lda))];
                
                for (int k = j + 1; k <= i - 1; k++) {
                    float _Complex aik = a[i + (((long)k) * ((long)lda))];
                    float _Complex akj = a[k + (((long)j) * ((long)lda))];
                    float re = ((__real__ aik) * (__real__ akj)) - ((__imag__ aik) * (__imag__ akj));
                    float im = ((__imag__ aik) * (__real__ akj)) + ((__real__ aik) * (__imag__ akj));
                    (__real__ aij) = (__real__ aij) - re;
                    (__imag__ aij) = (__imag__ aij) - im;
                }
                
                float _Complex ljj_inv = a[j + (((long)j) * ((long)lda))];
                float re = ((__real__ aij) * (__real__ ljj_inv)) + ((__imag__ aij) * (__imag__ ljj_inv));
                float im = ((__imag__ aij) * (__real__ ljj_inv)) - ((__real__ aij) * (__imag__ ljj_inv));
                (__real__ a[i + (((long)j) * ((long)lda))]) = -re;
                (__imag__ a[i + (((long)j) * ((long)lda))]) = -im;
            }
        }
        
        // Now compute A = L^(-H) * L^(-1) and store in lower triangle
        for (int j = 0; j < n; j++) {
            for (int i = j; i < n; i++) {
                float sum_re = 0.0F;
                float sum_im = 0.0F;
                
                for (int k = i; k < n; k++) {
                    float _Complex akj = a[k + (((long)j) * ((long)lda))];
                    float _Complex aki = a[k + (((long)i) * ((long)lda))];
                    // aki_conj * akj
                    float re = ((__real__ aki) * (__real__ akj)) + ((__imag__ aki) * (__imag__ akj));
                    float im = ((__real__ aki) * (__imag__ akj)) - ((__imag__ aki) * (__real__ akj));
                    sum_re = sum_re + re;
                    sum_im = sum_im + im;
                }
                
                (__real__ a[i + (((long)j) * ((long)lda))]) = sum_re;
                (__imag__ a[i + (((long)j) * ((long)lda))]) = sum_im;
            }
        }
    } else {
        // Invert upper triangular U in-place
        for (int j = n - 1; j >= 0; j--) {
            float _Complex ujj = a[j + (((long)j) * ((long)lda))];
            float mag_sq = ((__real__ ujj) * (__real__ ujj)) + ((__imag__ ujj) * (__imag__ ujj));
            
            if (mag_sq == 0.0F) {
                return j + 1;  // Singular matrix
            }
            
            // U[j,j] = 1 / U[j,j] via conjugate division
            (__real__ a[j + (((long)j) * ((long)lda))]) = (__real__ ujj) / mag_sq;
            (__imag__ a[j + (((long)j) * ((long)lda))]) = -((__imag__ ujj) / mag_sq);
            
            // Update A[j,i] for i > j
            for (int i = j + 1; i < n; i++) {
                float _Complex aji = a[j + (((long)i) * ((long)lda))];
                
                for (int k = j + 1; k <= i - 1; k++) {
                    float _Complex ajk = a[j + (((long)k) * ((long)lda))];
                    float _Complex aki = a[k + (((long)i) * ((long)lda))];
                    float re = ((__real__ ajk) * (__real__ aki)) - ((__imag__ ajk) * (__imag__ aki));
                    float im = ((__imag__ ajk) * (__real__ aki)) + ((__real__ ajk) * (__imag__ aki));
                    (__real__ aji) = (__real__ aji) - re;
                    (__imag__ aji) = (__imag__ aji) - im;
                }
                
                float _Complex ujj_inv = a[j + (((long)j) * ((long)lda))];
                float re = ((__real__ aji) * (__real__ ujj_inv)) + ((__imag__ aji) * (__imag__ ujj_inv));
                float im = ((__imag__ aji) * (__real__ ujj_inv)) - ((__real__ aji) * (__imag__ ujj_inv));
                (__real__ a[j + (((long)i) * ((long)lda))]) = -re;
                (__imag__ a[j + (((long)i) * ((long)lda))]) = -im;
            }
        }
        
        // Now compute A = U^(-H) * U^(-1) and store in upper triangle
        for (int j = 0; j < n; j++) {
            for (int i = 0; i <= j; i++) {
                float sum_re = 0.0F;
                float sum_im = 0.0F;
                
                for (int k = 0; k <= i; k++) {
                    float _Complex aik = a[k + (((long)i) * ((long)lda))];
                    float _Complex akj = a[k + (((long)j) * ((long)lda))];
                    // aik_conj * akj
                    float re = ((__real__ aik) * (__real__ akj)) + ((__imag__ aik) * (__imag__ akj));
                    float im = ((__real__ aik) * (__imag__ akj)) - ((__imag__ aik) * (__real__ akj));
                    sum_re = sum_re + re;
                    sum_im = sum_im + im;
                }
                
                (__real__ a[i + (((long)j) * ((long)lda))]) = sum_re;
                (__imag__ a[i + (((long)j) * ((long)lda))]) = sum_im;
            }
        }
    }
    
    return 0;
}

