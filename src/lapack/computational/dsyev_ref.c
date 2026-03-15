#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/**
 * DSYEV - Compute eigendecomposition of symmetric matrix (double precision)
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
int dsyev_ref(const char *jobz, const char *uplo, int n, double *a, int lda, double *w, double *z, int ldz) {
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
                z[i + (((long)j) * ((long)ldz))] = (i == j) ? 1.0 : 0.0;
            }
        }
    }
    
    // Jacobi iteration: rotate to diagonalize
    const int max_iter = 100;
    const double tol = 1e-12;
    
    for (int iter = 0; iter < max_iter; iter++) {
        double off_diag = 0.0;
        
        // Find largest off-diagonal element
        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                double aij = a[i + (((long)j) * ((long)lda))];
                off_diag = off_diag + (aij * aij);
            }
        }
        
        off_diag = sqrt(off_diag);
        
        if (off_diag < tol) {
            break;  // Converged
        }
        
        // Apply Jacobi rotations
        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                double aii = a[i + (((long)i) * ((long)lda))];
                double ajj = a[j + (((long)j) * ((long)lda))];
                double aij = a[i + (((long)j) * ((long)lda))];
                
                if (aij != 0.0) {
                    // Compute rotation angle
                    double diff = ajj - aii;
                    double theta = 0.5 * atan(2.0 * aij / (diff + 1e-20));
                    double c = cos(theta);
                    double s = sin(theta);
                    
                    // Rotate A
                    for (int k = 0; k < n; k++) {
                        if (k != i && k != j) {
                            double aik = a[i + (((long)k) * ((long)lda))];
                            double ajk = a[j + (((long)k) * ((long)lda))];
                            
                            a[i + (((long)k) * ((long)lda))] = (c * aik) - (s * ajk);
                            a[k + (((long)i) * ((long)lda))] = (c * aik) - (s * ajk);
                            a[j + (((long)k) * ((long)lda))] = (s * aik) + (c * ajk);
                            a[k + (((long)j) * ((long)lda))] = (s * aik) + (c * ajk);
                        }
                    }
                    
                    // Update diagonal
                    a[i + (((long)i) * ((long)lda))] = (c * c * aii) - (2.0 * s * c * aij) + (s * s * ajj);
                    a[j + (((long)j) * ((long)lda))] = (s * s * aii) + (2.0 * s * c * aij) + (c * c * ajj);
                    a[i + (((long)j) * ((long)lda))] = 0.0;
                    a[j + (((long)i) * ((long)lda))] = 0.0;
                    
                    // Rotate eigenvectors
                    if (*jobz == 'V') {
                        for (int k = 0; k < n; k++) {
                            double zki = z[k + (((long)i) * ((long)ldz))];
                            double zkj = z[k + (((long)j) * ((long)ldz))];
                            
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

/* Fortran ABI export: dsyev_ delegates to dsyev_ref, using a as in-place eigenvector storage */
FBR_EXPORT void dsyev_(char *jobz, char *uplo, int *n, double *a, int *lda,
            double *w, double *work, int *lwork, int *info) {
    (void)work; (void)lwork;
    *info = dsyev_ref(jobz, uplo, *n, a, *lda, w, a, *lda);
}

FBR_EXPORT void dsyev(char *jobz, char *uplo, int *n, double *a, int *lda,
           double *w, double *work, int *lwork, int *info) {
    dsyev_(jobz, uplo, n, a, lda, w, work, lwork, info);
}


