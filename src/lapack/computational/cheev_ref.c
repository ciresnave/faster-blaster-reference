#include "../../../include/complex_math_builtins.h"
#include <math.h>

/**
 * CHEEV - Compute eigendecomposition of Hermitian matrix (single complex)
 *
 * Computes all eigenvalues and eigenvectors of Hermitian matrix A
 * Uses Jacobi's method for small to medium matrices
 * Eigenvalues are real, eigenvectors are complex
 *
 * Parameters:
 *  jobz  - 'E' for eigenvalues only, 'V' for eigenvalues and eigenvectors
 *  uplo  - 'L' for lower, 'U' for upper triangle
 *  n     - Order of matrix A
 *  a     - Hermitian matrix A, dimension (lda, n)
 *  lda   - Leading dimension of A
 *  w     - Eigenvalue array (real), dimension (n)
 *  z     - Eigenvector matrix (if jobz='V'), dimension (ldz, n)
 *  ldz   - Leading dimension of Z
 *
 * Returns:
 *  0 on success
 */
int cheev_ref(const char *jobz, const char *uplo, int n, float _Complex *a, int lda, float *w, float _Complex *z, int ldz) {
    if (n < 0) {
        return -3;
    }
    
    if (lda < ((n > 1) ? n : 1)) {
        return -5;
    }
    
    if (ldz < ((n > 1) ? n : 1)) {
        return -8;
    }
    
    if (n == 0) {
        return 0;
    }
    
    // Make full Hermitian matrix
    if (*uplo == 'L') {
        for (int j = 0; j < n; j++) {
            for (int i = j + 1; i < n; i++) {
                float _Complex aij = a[i + (((long)j) * ((long)lda))];
                (__real__ a[j + (((long)i) * ((long)lda))]) = (__real__ aij);
                (__imag__ a[j + (((long)i) * ((long)lda))]) = -((__imag__ aij));
            }
        }
    } else {
        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                float _Complex aji = a[j + (((long)i) * ((long)lda))];
                (__real__ a[i + (((long)j) * ((long)lda))]) = (__real__ aji);
                (__imag__ a[i + (((long)j) * ((long)lda))]) = -((__imag__ aji));
            }
        }
    }
    
    // Initialize eigenvector matrix if needed
    if (*jobz == 'V') {
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                if (i == j) {
                    (__real__ z[i + (((long)j) * ((long)ldz))]) = 1.0F;
                    (__imag__ z[i + (((long)j) * ((long)ldz))]) = 0.0F;
                } else {
                    (__real__ z[i + (((long)j) * ((long)ldz))]) = 0.0F;
                    (__imag__ z[i + (((long)j) * ((long)ldz))]) = 0.0F;
                }
            }
        }
    }
    
    // Jacobi iteration: rotate to diagonalize
    const int max_iter = 100;
    const float tol = 1e-6F;
    
    for (int iter = 0; iter < max_iter; iter++) {
        float off_diag = 0.0F;
        
        // Frobenius norm of off-diagonal
        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                float _Complex aij = a[i + (((long)j) * ((long)lda))];
                float mag_sq = ((__real__ aij) * (__real__ aij)) + ((__imag__ aij) * (__imag__ aij));
                off_diag = off_diag + mag_sq;
            }
        }
        
        off_diag = sqrtf(off_diag);
        
        if (off_diag < tol) {
            break;  // Converged
        }
        
        // Apply rotations
        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                float aii = (__real__ a[i + (((long)i) * ((long)lda))]);
                float ajj = (__real__ a[j + (((long)j) * ((long)lda))]);
                float _Complex aij = a[i + (((long)j) * ((long)lda))];
                
                if (((__real__ aij) != 0.0F) || ((__imag__ aij) != 0.0F)) {
                    // Compute Givens rotation angle
                    float diff = ajj - aii;
                    float theta = 0.5F * atanf(2.0F * (__real__ aij) / (diff + 1e-20F));
                    float c = cosf(theta);
                    float s = sinf(theta);
                    
                    // Rotate A: A' = G^H * A * G
                    for (int k = 0; k < n; k++) {
                        if (k != i && k != j) {
                            float _Complex aik = a[i + (((long)k) * ((long)lda))];
                            float _Complex ajk = a[j + (((long)k) * ((long)lda))];
                            
                            float re_ik = (c * (__real__ aik)) - (s * (__real__ ajk));
                            float im_ik = (c * (__imag__ aik)) - (s * (__imag__ ajk));
                            float re_jk = (s * (__real__ aik)) + (c * (__real__ ajk));
                            float im_jk = (s * (__imag__ aik)) + (c * (__imag__ ajk));
                            
                            (__real__ a[i + (((long)k) * ((long)lda))]) = re_ik;
                            (__imag__ a[i + (((long)k) * ((long)lda))]) = im_ik;
                            (__real__ a[k + (((long)i) * ((long)lda))]) = re_ik;
                            (__imag__ a[k + (((long)i) * ((long)lda))]) = -(im_ik);
                            (__real__ a[j + (((long)k) * ((long)lda))]) = re_jk;
                            (__imag__ a[j + (((long)k) * ((long)lda))]) = im_jk;
                            (__real__ a[k + (((long)j) * ((long)lda))]) = re_jk;
                            (__imag__ a[k + (((long)j) * ((long)lda))]) = -(im_jk);
                        }
                    }
                    
                    // Update diagonal (should become more diagonal)
                    (__real__ a[i + (((long)i) * ((long)lda))]) = (c * c * aii) + (s * s * ajj);
                    (__imag__ a[i + (((long)i) * ((long)lda))]) = 0.0F;
                    (__real__ a[j + (((long)j) * ((long)lda))]) = (s * s * aii) + (c * c * ajj);
                    (__imag__ a[j + (((long)j) * ((long)lda))]) = 0.0F;
                    (__real__ a[i + (((long)j) * ((long)lda))]) = 0.0F;
                    (__imag__ a[i + (((long)j) * ((long)lda))]) = 0.0F;
                    (__real__ a[j + (((long)i) * ((long)lda))]) = 0.0F;
                    (__imag__ a[j + (((long)i) * ((long)lda))]) = 0.0F;
                    
                    // Rotate eigenvectors
                    if (*jobz == 'V') {
                        for (int k = 0; k < n; k++) {
                            float _Complex zki = z[k + (((long)i) * ((long)ldz))];
                            float _Complex zkj = z[k + (((long)j) * ((long)ldz))];
                            
                            float re = (c * (__real__ zki)) - (s * (__real__ zkj));
                            float im = (c * (__imag__ zki)) - (s * (__imag__ zkj));
                            (__real__ z[k + (((long)i) * ((long)ldz))]) = re;
                            (__imag__ z[k + (((long)i) * ((long)ldz))]) = im;
                            
                            re = (s * (__real__ zki)) + (c * (__real__ zkj));
                            im = (s * (__imag__ zki)) + (c * (__imag__ zkj));
                            (__real__ z[k + (((long)j) * ((long)ldz))]) = re;
                            (__imag__ z[k + (((long)j) * ((long)ldz))]) = im;
                        }
                    }
                }
            }
        }
    }
    
    // Extract eigenvalues (diagonal elements, which should be real)
    for (int i = 0; i < n; i++) {
        w[i] = (__real__ a[i + (((long)i) * ((long)lda))]);
    }
    
    return 0;
}
