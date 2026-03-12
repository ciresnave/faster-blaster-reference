#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>
/**
 * SPOTRS - Solve linear system using Cholesky factorization (single precision)
 * Row-major storage: element (row,col) at a[row*lda + col], b[row*ldb + col].
 */
FBR_EXPORT int spotrs_ref(char uplo, int n, const float *a, int lda, float *b, int ldb, int nrhs) {
    if (uplo != 'L' && uplo != 'U') { return -1; }
    if (n < 0 || nrhs < 0) { return -2; }
    if (lda < ((n > 1) ? n : 1)) { return -4; }
    if (ldb < ((n > 1) ? n : 1)) { return -6; }
    if (n == 0 || nrhs == 0) { return 0; }

    if (uplo == 'L') {
        /* Forward: solve L*Y = B  (L[i][k] = a[i*lda+k] for k<i) */
        for (int j = 0; j < nrhs; j++) {
            for (int i = 0; i < n; i++) {
                float sum = b[(((long)i) * ((long)ldb)) + j];
                for (int k = 0; k < i; k++) {
                    sum = sum - (a[(((long)i) * ((long)lda)) + k] * b[(((long)k) * ((long)ldb)) + j]);
                }
                b[(((long)i) * ((long)ldb)) + j] = sum / a[(((long)i) * ((long)lda)) + i];
            }
        }
        /* Back: solve L^T*X = Y  (L^T[i][k]=L[k][i]=a[k*lda+i] for k>i) */
        for (int j = 0; j < nrhs; j++) {
            for (int i = n - 1; i >= 0; i--) {
                float sum = b[(((long)i) * ((long)ldb)) + j];
                for (int k = i + 1; k < n; k++) {
                    sum = sum - (a[(((long)k) * ((long)lda)) + i] * b[(((long)k) * ((long)ldb)) + j]);
                }
                b[(((long)i) * ((long)ldb)) + j] = sum / a[(((long)i) * ((long)lda)) + i];
            }
        }
    } else {
        /* Forward: solve U^T*Y = B  (U^T[i][k]=U[k][i]=a[k*lda+i] for k<i) */
        for (int j = 0; j < nrhs; j++) {
            for (int i = 0; i < n; i++) {
                float sum = b[(((long)i) * ((long)ldb)) + j];
                for (int k = 0; k < i; k++) {
                    sum = sum - (a[(((long)k) * ((long)lda)) + i] * b[(((long)k) * ((long)ldb)) + j]);
                }
                b[(((long)i) * ((long)ldb)) + j] = sum / a[(((long)i) * ((long)lda)) + i];
            }
        }
        /* Back: solve U*X = Y  (U[i][k]=a[i*lda+k] for k>i) */
        for (int j = 0; j < nrhs; j++) {
            for (int i = n - 1; i >= 0; i--) {
                float sum = b[(((long)i) * ((long)ldb)) + j];
                for (int k = i + 1; k < n; k++) {
                    sum = sum - (a[(((long)i) * ((long)lda)) + k] * b[(((long)k) * ((long)ldb)) + j]);
                }
                b[(((long)i) * ((long)ldb)) + j] = sum / a[(((long)i) * ((long)lda)) + i];
            }
        }
    }
    return 0;
}
