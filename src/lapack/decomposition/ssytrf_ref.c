/* ssytrf_ref.c — Real single-precision symmetric indefinite LDL^T factorization.
 *
 * Algorithm: left-looking column LDL^T without Bunch-Kaufman pivoting (1x1 pivots only).
 * For well-conditioned symmetric matrices this is exact.
 *
 * Storage:  After factorization the matrix a stores:
 *   - diagonal[j] = D[j]   (pivot)
 *   - strict lower triangle: L[i,j] = a[i + j*lda]  (unit lower triangular; diagonal=1 implied)
 * IPIV[j] > 0: 1x1 pivot at 1-based column j+1.
 *
 * Returns 0 on success, j+1 if the j-th pivot is exactly zero (singular/ill-conditioned).
 *
 * NOTE: No Fortran aliases are exported here.  faster-blaster generates Fortran thunks
 *       automatically at runtime via conv_thunks.c.
 */
#include <blas_reference.h>

/* ─────────────────────────── lower storage ('L') ─────────────────────────── */
static int ssytrf_lower(int n, float *a, int lda, int *ipiv) {
    for (int j = 0; j < n; j++) {
        float d = a[j + j * lda];
        for (int k = 0; k < j; k++) {
            float ljk = a[j + k * lda];
            float dk = a[k + k * lda];
            d -= ljk * ljk * dk;
        }
        if (d == 0.0f) {
            return j + 1;
        }
        a[j + j * lda] = d;
        ipiv[j] = j + 1;

        for (int i = j + 1; i < n; i++) {
            float lij = a[i + j * lda];
            for (int k = 0; k < j; k++) {
                lij -= a[i + k * lda] * a[k + k * lda] * a[j + k * lda];
            }
            a[i + j * lda] = lij / d;
        }
    }
    return 0;
}

static int ssytrf_upper(int n, float *a, int lda, int *ipiv) {
    for (int j = n - 1; j >= 0; j--) {
        float d = a[j + j * lda];
        for (int k = j + 1; k < n; k++) {
            float ujk = a[j + k * lda];
            float dk = a[k + k * lda];
            d -= ujk * ujk * dk;
        }
        if (d == 0.0f) {
            return j + 1;
        }
        a[j + j * lda] = d;
        ipiv[j] = j + 1;

        for (int i = 0; i < j; i++) {
            float uij = a[i + j * lda];
            for (int k = j + 1; k < n; k++) {
                uij -= a[i + k * lda] * a[k + k * lda] * a[j + k * lda];
            }
            a[i + j * lda] = uij / d;
        }
    }
    return 0;
}

LAPACK_KERNEL int ssytrf_ref(char uplo, int n, float *a, int lda, int *ipiv) {
    if (n == 0)
        return 0;
    if (uplo == 'L' || uplo == 'l')
        return ssytrf_lower(n, a, lda, ipiv);
    return ssytrf_upper(n, a, lda, ipiv);
}
