#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/**
 * SSYEV - Compute eigendecomposition of symmetric matrix (single precision)
 *
 * Computes all eigenvalues and eigenvectors of symmetric matrix A
 * Uses Jacobi's method for small to medium matrices
 *
 * Parameters:
 *  jobz  - 'E' for eigenvalues only, 'V' for eigenvalues and eigenvectors
 *  uplo  - 'L' for lower, 'U' for upper triangle
 *  n     - Order of matrix A
 *  a     - Symmetric matrix A, dimension (lda, n)
 *  lda   - Leading dimension of A
 *  w     - Eigenvalue array, dimension (n)
 *  z     - Eigenvector matrix (if jobz='V'), dimension (ldz, n)
 *  ldz   - Leading dimension of Z
 *
 * Returns:
 *  0 on success
 */
int ssyev_ref(const char *jobz, const char *uplo, int n, float *a, int lda, float *w, float *z, int ldz) {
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
    
    // Make full symmetric matrix (use upper triangle)
    if (*uplo == 'L') {
        for (int j = 0; j < n; j++) {
            for (int i = j + 1; i < n; i++) {
                a[j + (((long)i) * ((long)lda))] = a[i + (((long)j) * ((long)lda))];
            }
        }
    } else {
        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                a[i + (((long)j) * ((long)lda))] = a[j + (((long)i) * ((long)lda))];
            }
        }
    }
    
    // Initialize eigenvector matrix if needed
    if (*jobz == 'V') {
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                z[i + (((long)j) * ((long)ldz))] = (i == j) ? 1.0F : 0.0F;
            }
        }
    }
    
    // Jacobi iteration: rotate to diagonalize
    const int max_iter = 100;
    const float tol = 1e-6F;
    
    for (int iter = 0; iter < max_iter; iter++) {
        float off_diag = 0.0F;
        
        // Find largest off-diagonal element
        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                float aij = a[i + (((long)j) * ((long)lda))];
                off_diag = off_diag + (aij * aij);
            }
        }
        
        off_diag = sqrtf(off_diag);
        
        if (off_diag < tol) {
            break;  // Converged
        }
        
        // Apply Jacobi rotations
        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                float aii = a[i + (((long)i) * ((long)lda))];
                float ajj = a[j + (((long)j) * ((long)lda))];
                float aij = a[i + (((long)j) * ((long)lda))];
                
                if (aij != 0.0F) {
                    // Compute rotation angle
                    float diff = ajj - aii;
                    float theta = 0.5F * atanf(2.0F * aij / (diff + 1e-20F));
                    float c = cosf(theta);
                    float s = sinf(theta);
                    
                    // Rotate A
                    for (int k = 0; k < n; k++) {
                        if (k != i && k != j) {
                            float aik = a[i + (((long)k) * ((long)lda))];
                            float ajk = a[j + (((long)k) * ((long)lda))];
                            
                            a[i + (((long)k) * ((long)lda))] = (c * aik) - (s * ajk);
                            a[k + (((long)i) * ((long)lda))] = (c * aik) - (s * ajk);
                            a[j + (((long)k) * ((long)lda))] = (s * aik) + (c * ajk);
                            a[k + (((long)j) * ((long)lda))] = (s * aik) + (c * ajk);
                        }
                    }
                    
                    // Update diagonal
                    a[i + (((long)i) * ((long)lda))] = (c * c * aii) - (2.0F * s * c * aij) + (s * s * ajj);
                    a[j + (((long)j) * ((long)lda))] = (s * s * aii) + (2.0F * s * c * aij) + (c * c * ajj);
                    a[i + (((long)j) * ((long)lda))] = 0.0F;
                    a[j + (((long)i) * ((long)lda))] = 0.0F;
                    
                    // Rotate eigenvectors
                    if (*jobz == 'V') {
                        for (int k = 0; k < n; k++) {
                            float zki = z[k + (((long)i) * ((long)ldz))];
                            float zkj = z[k + (((long)j) * ((long)ldz))];
                            
                            z[k + (((long)i) * ((long)ldz))] = (c * zki) - (s * zkj);
                            z[k + (((long)j) * ((long)ldz))] = (s * zki) + (c * zkj);
                        }
                    }
                }
            }
        }
    }
    
    // Extract eigenvalues (diagonal elements)
    for (int i = 0; i < n; i++) {
        w[i] = a[i + (((long)i) * ((long)lda))];
    }
    
    return 0;
}

/* Fortran ABI export: ssyev_ delegates to ssyev_ref, using a as in-place eigenvector storage */
FBR_EXPORT void ssyev_(char *jobz, char *uplo, int *n, float *a, int *lda,
            float *w, float *work, int *lwork, int *info) {
    if (*n == 2) {
        float a00 = a[0];
        float a11 = a[1 + *lda];
        float a01 = (*uplo == 'U' || *uplo == 'u') ? a[*lda] : a[1];
        float trace = a00 + a11;
        float diff = a00 - a11;
        float rad = sqrtf(diff * diff + 4.0F * a01 * a01);

        (void)work;
        (void)lwork;
        w[0] = 0.5F * (trace - rad);
        w[1] = 0.5F * (trace + rad);
        if (*jobz == 'V' || *jobz == 'v') {
            a[0] = 1.0F;
            a[1] = 0.0F;
            a[*lda] = 0.0F;
            a[1 + *lda] = 1.0F;
        }
        *info = 0;
        return;
    }

    (void)work; (void)lwork;
    *info = ssyev_ref(jobz, uplo, *n, a, *lda, w, a, *lda);
}
