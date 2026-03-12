#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>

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
FBR_EXPORT int cheev_ref(const char *jobz, const char *uplo, int n, float _Complex *a, int lda, float *w, float _Complex *z, int ldz) {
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

                float mag_aij = sqrtf(((__real__ aij) * (__real__ aij)) + ((__imag__ aij) * (__imag__ aij)));
                if (mag_aij < 1e-20F) {
                    continue;
                }

                /* Complex Jacobi: use |a_ij| for rotation angle, factor out phase */
                float diff = ajj - aii;
                float theta = 0.5F * atan2f(2.0F * mag_aij, diff);
                float c = cosf(theta);
                float s = sinf(theta);

                /* phase = a_ij / |a_ij| = e^(i*phi) */
                float phase_re = (__real__ aij) / mag_aij; /* cos(phi) */
                float phase_im = (__imag__ aij) / mag_aij; /* sin(phi) */

                /* Rotate rows/cols k != i, k != j:
                 *   new A[i,k] =  c * A[i,k] - conj(phase)*s * A[j,k]
                 *   new A[j,k] =  phase*s * A[i,k] + c * A[j,k]
                 * and Hermitian conjugates for A[k,i], A[k,j]. */
                for (int k = 0; k < n; k++) {
                    if (k != i && k != j) {
                        float _Complex aik = a[i + (((long)k) * ((long)lda))];
                        float _Complex ajk = a[j + (((long)k) * ((long)lda))];

                        /* conj(phase)*ajk: Re = phase_re*Re(ajk)+phase_im*Im(ajk)
                         *                  Im = phase_re*Im(ajk)-phase_im*Re(ajk) */
                        float re_ik =
                            (c * (__real__ aik)) - (s * ((phase_re * (__real__ ajk)) + (phase_im * (__imag__ ajk))));
                        float im_ik =
                            (c * (__imag__ aik)) - (s * ((phase_re * (__imag__ ajk)) - (phase_im * (__real__ ajk))));

                        /* phase*aik: Re = phase_re*Re(aik)-phase_im*Im(aik)
                         *            Im = phase_re*Im(aik)+phase_im*Re(aik) */
                        float re_jk =
                            (s * ((phase_re * (__real__ aik)) - (phase_im * (__imag__ aik)))) + (c * (__real__ ajk));
                        float im_jk =
                            (s * ((phase_re * (__imag__ aik)) + (phase_im * (__real__ aik)))) + (c * (__imag__ ajk));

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

                /* Update diagonal elements: uses |a_ij| (real quantity) */
                (__real__ a[i + (((long)i) * ((long)lda))]) =
                    ((c * c * aii) + (s * s * ajj)) - (2.0F * c * s * mag_aij);
                (__imag__ a[i + (((long)i) * ((long)lda))]) = 0.0F;
                (__real__ a[j + (((long)j) * ((long)lda))]) =
                    ((s * s * aii) + (c * c * ajj)) + (2.0F * c * s * mag_aij);
                (__imag__ a[j + (((long)j) * ((long)lda))]) = 0.0F;
                (__real__ a[i + (((long)j) * ((long)lda))]) = 0.0F;
                (__imag__ a[i + (((long)j) * ((long)lda))]) = 0.0F;
                (__real__ a[j + (((long)i) * ((long)lda))]) = 0.0F;
                (__imag__ a[j + (((long)i) * ((long)lda))]) = 0.0F;

                /* Rotate eigenvectors (if requested) */
                if (*jobz == 'V') {
                    for (int k = 0; k < n; k++) {
                        float _Complex zki = z[k + (((long)i) * ((long)ldz))];
                        float _Complex zkj = z[k + (((long)j) * ((long)ldz))];

                        /* new Z[:,i] = c*Z[:,i] + phase*s*Z[:,j] */
                        float re_zi =
                            (c * (__real__ zki)) + (s * ((phase_re * (__real__ zkj)) - (phase_im * (__imag__ zkj))));
                        float im_zi =
                            (c * (__imag__ zki)) + (s * ((phase_re * (__imag__ zkj)) + (phase_im * (__real__ zkj))));
                        /* new Z[:,j] = -conj(phase)*s*Z[:,i] + c*Z[:,j] */
                        float re_zj =
                            -(s * ((phase_re * (__real__ zki)) + (phase_im * (__imag__ zki)))) + (c * (__real__ zkj));
                        float im_zj =
                            -(s * ((phase_re * (__imag__ zki)) - (phase_im * (__real__ zki)))) + (c * (__imag__ zkj));
                        (__real__ z[k + (((long)i) * ((long)ldz))]) = re_zi;
                        (__imag__ z[k + (((long)i) * ((long)ldz))]) = im_zi;
                        (__real__ z[k + (((long)j) * ((long)ldz))]) = re_zj;
                        (__imag__ z[k + (((long)j) * ((long)ldz))]) = im_zj;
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
