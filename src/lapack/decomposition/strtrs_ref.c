#include <string.h>

/**
 * STRTRS - Solve triangular system T*X = B (single precision)
 *
 * Solves T*X = B where T is triangular
 *
 * Parameters:
 *  uplo   - 'U'=upper, 'L'=lower triangular
 *  trans  - 'N'=no transpose, 'T'=transpose, 'C'=conjugate transpose
 *  diag   - 'N'=non-unit, 'U'=unit diagonal
 *  n      - Size of matrix
 *  nrhs   - Number of right-hand sides
 *  a      - Triangular matrix (lda, n)
 *  lda    - Leading dimension of a
 *  b      - RHS/solution (ldb, nrhs)
 *  ldb    - Leading dimension of b
 *
 * Returns:
 *  0 if successful, >0 if singular, <0 if invalid input
 */
int strtrs_ref(const char *uplo, const char *trans, const char *diag, int n, int nrhs, const float *a, int lda,
               float *b, int ldb) {
    // Parameter validation
    if (n < 0 || nrhs < 0)
        return -4;
    if (lda < ((n > 1) ? n : 1))
        return -6;
    if (ldb < ((n > 1) ? n : 1))
        return -8;

    // Check for singular diagonal (if non-unit diagonal)
    if (*diag == 'N') {
        for (int i = 0; i < n; i++) {
            if (a[i + (((long)i) * ((long)lda))] == 0.0f) {
                return i + 1; // Singular at position i+1
            }
        }
    }

    // Solve for each RHS
    for (int k = 0; k < nrhs; k++) {
        if (*uplo == 'U') {
            // Upper triangular: solve T*x = b from bottom to top
            if (*trans == 'N') {
                // No transpose
                for (int i = n - 1; i >= 0; i--) {
                    float sum = b[i + (((long)k) * ((long)ldb))];
                    for (int j = i + 1; j < n; j++) {
                        sum = sum - (a[i + (((long)j) * ((long)lda))] * b[j + (((long)k) * ((long)ldb))]);
                    }

                    float aii = a[i + (((long)i) * ((long)lda))];
                    if (*diag == 'U') {
                        b[i + (((long)k) * ((long)ldb))] = sum;
                    } else {
                        if (aii == 0.0f)
                            return i + 1;
                        b[i + (((long)k) * ((long)ldb))] = sum / aii;
                    }
                }
            } else {
                // Transpose: T^T*x = b, solve from top to bottom
                for (int i = 0; i < n; i++) {
                    float sum = b[i + (((long)k) * ((long)ldb))];
                    for (int j = 0; j < i; j++) {
                        sum = sum - (a[j + (((long)i) * ((long)lda))] * b[j + (((long)k) * ((long)ldb))]);
                    }

                    float aii = a[i + (((long)i) * ((long)lda))];
                    if (*diag == 'U') {
                        b[i + (((long)k) * ((long)ldb))] = sum;
                    } else {
                        if (aii == 0.0f)
                            return i + 1;
                        b[i + (((long)k) * ((long)ldb))] = sum / aii;
                    }
                }
            }
        } else {
            // Lower triangular: solve T*x = b from top to bottom
            if (*trans == 'N') {
                // No transpose
                for (int i = 0; i < n; i++) {
                    float sum = b[i + (((long)k) * ((long)ldb))];
                    for (int j = 0; j < i; j++) {
                        sum = sum - (a[i + (((long)j) * ((long)lda))] * b[j + (((long)k) * ((long)ldb))]);
                    }

                    float aii = a[i + (((long)i) * ((long)lda))];
                    if (*diag == 'U') {
                        b[i + (((long)k) * ((long)ldb))] = sum;
                    } else {
                        if (aii == 0.0f)
                            return i + 1;
                        b[i + (((long)k) * ((long)ldb))] = sum / aii;
                    }
                }
            } else {
                // Transpose: T^T*x = b, solve from bottom to top
                for (int i = n - 1; i >= 0; i--) {
                    float sum = b[i + (((long)k) * ((long)ldb))];
                    for (int j = i + 1; j < n; j++) {
                        sum = sum - (a[j + (((long)i) * ((long)lda))] * b[j + (((long)k) * ((long)ldb))]);
                    }

                    float aii = a[i + (((long)i) * ((long)lda))];
                    if (*diag == 'U') {
                        b[i + (((long)k) * ((long)ldb))] = sum;
                    } else {
                        if (aii == 0.0f)
                            return i + 1;
                        b[i + (((long)k) * ((long)ldb))] = sum / aii;
                    }
                }
            }
        }
    }

    return 0;
}

