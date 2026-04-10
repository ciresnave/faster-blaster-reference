#include "../include/complex_math_builtins.h"
/**
 * ZSYTRS - Solve complex symmetric system A*X=B after factorisation (double precision)
 *
 * Complex SYMMETRIC (not Hermitian): A^T = A, so no conjugation in the solve.
 * Column-major layout: a[i + j*lda] is element at row i, column j.
 * Factored form (uplo='U'): A = U^T * D * U  (U unit upper triangular, D diagonal)
 * Factored form (uplo='L'): A = L  * D * L^T (L unit lower triangular, D diagonal)
 *
 * ipiv is accepted for API compatibility but is not applied (unpivoted solve).
 */
int zsytrs_ref(const char *uplo, int n, int nrhs, const double _Complex *a, int lda,
               const int *ipiv, double _Complex *b, int ldb, int *info) {
    (void)ipiv;
    if (n < 0)                  { *info = -2; return -2; }
    if (nrhs < 0)               { *info = -3; return -3; }
    if (lda < (n > 1 ? n : 1)) { *info = -5; return -5; }
    if (ldb < (n > 1 ? n : 1)) { *info = -8; return -8; }
    *info = 0;

    if (*uplo == 'U' || *uplo == 'u') {
        for (int col = 0; col < nrhs; col++) {
            /* Step 1: forward substitution — solve U^T * y = b */
            for (int i = 1; i < n; i++) {
                double _Complex sum = b[i + (long)col * ldb];
                for (int k = 0; k < i; k++)
                    sum -= a[k + (long)i * lda] * b[k + (long)col * ldb];
                b[i + (long)col * ldb] = sum;
            }
            /* Step 2: diagonal — solve D * z = y */
            for (int i = 0; i < n; i++) {
                double _Complex diag = a[i + (long)i * lda];
                if (diag == 0.0) { *info = i + 1; return i + 1; }
                b[i + (long)col * ldb] /= diag;
            }
            /* Step 3: backward substitution — solve U * x = z */
            for (int i = n - 2; i >= 0; i--) {
                double _Complex sum = b[i + (long)col * ldb];
                for (int k = i + 1; k < n; k++)
                    sum -= a[i + (long)k * lda] * b[k + (long)col * ldb];
                b[i + (long)col * ldb] = sum;
            }
        }
    } else {
        for (int col = 0; col < nrhs; col++) {
            /* Step 1: forward substitution — solve L * y = b */
            for (int i = 1; i < n; i++) {
                double _Complex sum = b[i + (long)col * ldb];
                for (int k = 0; k < i; k++)
                    sum -= a[i + (long)k * lda] * b[k + (long)col * ldb];
                b[i + (long)col * ldb] = sum;
            }
            /* Step 2: diagonal — solve D * z = y */
            for (int i = 0; i < n; i++) {
                double _Complex diag = a[i + (long)i * lda];
                if (diag == 0.0) { *info = i + 1; return i + 1; }
                b[i + (long)col * ldb] /= diag;
            }
            /* Step 3: backward substitution — solve L^T * x = z */
            for (int i = n - 2; i >= 0; i--) {
                double _Complex sum = b[i + (long)col * ldb];
                for (int k = i + 1; k < n; k++)
                    sum -= a[k + (long)i * lda] * b[k + (long)col * ldb];
                b[i + (long)col * ldb] = sum;
            }
        }
    }
    return 0;
}
