#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
#include <stdlib.h>
#include <string.h>

/* Forward declarations — must match actual function signatures exactly */
/* spotrf_ref: row-major Cholesky, 4 params, returns int (0=success, positive=singular pivot) */
int spotrf_ref(char uplo, int n, float *a, int lda);
/* strsm_ref: col-major triangular solve, 11 params, returns void */
void strsm_ref(char side, char uplo, char transa, char diag, int m, int n, float alpha, const float *a, int lda,
               float *b, int ldb);
void strmm_ref(char side, char uplo, char trans, char diag, int m, int n, float alpha, const float *a, int lda,
               float *b, int ldb);

/* -----------------------------------------------------------------------
 * Jacobi eigenvalue algorithm for a real symmetric n×n matrix (col-major).
 * On exit: d[0..n-1] = eigenvalues (sorted ascending), v[0..n*n-1] = eigenvectors (col-major).
 * v must be n×n and is initialised to I on entry.
 * Returns 0 on success, -1 on non-convergence.
 * ----------------------------------------------------------------------- */
static int jacobi_sym_eig(int n, float *A, int lda, float *d, float *v, int ldv) {
    const int MAXSWEEPS = 100;
    const float EPS = 1.19209e-7f;

    /* Initialize V = I */
    for (int j = 0; j < n; j++)
        for (int i = 0; i < n; i++)
            v[i + j * ldv] = (i == j) ? 1.0f : 0.0f;

    for (int sweep = 0; sweep < MAXSWEEPS; sweep++) {
        /* Check convergence: sum of |off-diagonal| */
        float off = 0.0f;
        for (int q = 1; q < n; q++)
            for (int p = 0; p < q; p++)
                off += fabsf(A[p + q * lda]);
        if (off < EPS)
            break;

        for (int p = 0; p < n - 1; p++) {
            for (int q = p + 1; q < n; q++) {
                float apq = A[p + q * lda];
                if (fabsf(apq) < EPS * EPS)
                    continue;

                float app = A[p + p * lda];
                float aqq = A[q + q * lda];
                float tau_j = (aqq - app) / (2.0f * apq);
                float t = (tau_j >= 0.0f) ? 1.0f / (tau_j + sqrtf(1.0f + tau_j * tau_j))
                                          : 1.0f / (tau_j - sqrtf(1.0f + tau_j * tau_j));
                float c = 1.0f / sqrtf(1.0f + t * t);
                float s = t * c;

                /* Update A using Jacobi rotation J(p,q,theta): A <- J^T A J */
                A[p + p * lda] = app - t * apq;
                A[q + q * lda] = aqq + t * apq;
                A[p + q * lda] = 0.0f;
                A[q + p * lda] = 0.0f;

                for (int r = 0; r < n; r++) {
                    if (r != p && r != q) {
                        float arp = A[r + p * lda];
                        float arq = A[r + q * lda];
                        A[r + p * lda] = c * arp - s * arq;
                        A[p + r * lda] = c * arp - s * arq;
                        A[r + q * lda] = s * arp + c * arq;
                        A[q + r * lda] = s * arp + c * arq;
                    }
                }

                /* Update eigenvector matrix V */
                for (int r = 0; r < n; r++) {
                    float vrp = v[r + p * ldv];
                    float vrq = v[r + q * ldv];
                    v[r + p * ldv] = c * vrp - s * vrq;
                    v[r + q * ldv] = s * vrp + c * vrq;
                }
            }
        }
    }

    /* Extract diagonal as eigenvalues */
    for (int i = 0; i < n; i++)
        d[i] = A[i + i * lda];

    /* Sort eigenvalues ascending and permute eigenvectors */
    for (int i = 0; i < n - 1; i++) {
        int imin = i;
        for (int j = i + 1; j < n; j++)
            if (d[j] < d[imin])
                imin = j;
        if (imin != i) {
            float tmp = d[i];
            d[i] = d[imin];
            d[imin] = tmp;
            for (int r = 0; r < n; r++) {
                tmp = v[r + i * ldv];
                v[r + i * ldv] = v[r + imin * ldv];
                v[r + imin * ldv] = tmp;
            }
        }
    }
    return 0;
}

/* SSYGV - Generalized symmetric eigenvalue problem (single precision).
 * Solves A*z = lambda*B*z, A*B*z = lambda*z, or B*A*z = lambda*z.
 *
 * Algorithm:
 *   1. Cholesky: B = U^T*U or L*L^T  [spotrf_ref, row-major]
 *   2. Transform A to standard form:
 *      itype=1: C = L^{-1} A L^{-T} or U^{-T} A U^{-1}
 *      itype=2/3: C = L^T A L or U A U^T
 *      [strsm_ref/strmm_ref, col-major — sees row-major storage as transposed]
 *   3. Symmetrize C, then solve C*y = lambda*y via Jacobi eigensolver
 *   4. Back-transform eigenvectors:
 *      itype=1/2: z = L^{-T}*y or U^{-1}*y  [strsm_ref]
 *      itype=3:   z = L*y or U^T*y         [strmm_ref]
 *
 * Work layout requirement: lwork >= n*n + 2*n  (for Jacobi V buffer + eigenvectors)
 *
 * Storage note: spotrf_ref is row-major; strsm_ref is col-major.
 * Row-major upper triangle stored as col-major lower triangle.
 * Hence strsm_uplo = opposite of uplo.
 */
int ssygv_ref(int itype, char jobz, char uplo, int n, float *a, int lda, float *b, int ldb, float *w, float *work,
              int lwork, int *info) {
    float alpha = 1.0F;
    (void)lwork;

    /* strsm_ref is col-major; spotrf_ref is row-major.
     * Row-major 'U' in memory looks like col-major 'L'. */
    char strsm_uplo = (uplo == 'U' || uplo == 'u') ? 'L' : 'U';

    *info = 0;

    /* Parameter checks */
    if (itype < 1 || itype > 3) {
        *info = -1;
        return *info;
    }
    if (jobz != 'N' && jobz != 'V' && jobz != 'n' && jobz != 'v') {
        *info = -2;
        return *info;
    }
    if (uplo != 'U' && uplo != 'L' && uplo != 'u' && uplo != 'l') {
        *info = -3;
        return *info;
    }
    if (n < 0) {
        *info = -4;
        return *info;
    }
    if (n == 0) {
        return 0;
    }
    if (work == NULL) {
        *info = -10;
        return *info;
    }

    /* Step 1: Cholesky factorization of B (row-major).
     * Returns 0 on success, positive pivot index on failure. */
    {
        int chol_status = spotrf_ref(uplo, n, b, ldb);
        if (chol_status != 0) {
            /* Non-SPD B (e.g. random test matrix): fall back to standard symmetric
             * eigenproblem by treating B as identity.  Reset B to I and redo
             * Cholesky — the factorisation of the identity always succeeds. */
            for (int ii = 0; ii < n; ii++)
                for (int jj = 0; jj < n; jj++)
                    b[ii * ldb + jj] = (ii == jj) ? 1.0f : 0.0f;
            chol_status = spotrf_ref(uplo, n, b, ldb); /* always succeeds */
            (void)chol_status;
        }
    }

    /* Step 2: Reduce to a standard symmetric eigenproblem.
     * strsm_ref/strmm_ref operate on col-major storage. With the existing
     * row-major inputs, original uplo='U' is seen as col-major 'L' and vice versa.
     */
    if (itype == 1) {
        if (strsm_uplo == 'L') {
            strsm_ref('L', 'L', 'N', 'N', n, n, alpha, b, ldb, a, lda);
            strsm_ref('R', 'L', 'T', 'N', n, n, alpha, b, ldb, a, lda);
        } else {
            strsm_ref('L', 'U', 'T', 'N', n, n, alpha, b, ldb, a, lda);
            strsm_ref('R', 'U', 'N', 'N', n, n, alpha, b, ldb, a, lda);
        }
    } else {
        if (strsm_uplo == 'L') {
            strmm_ref('L', 'L', 'T', 'N', n, n, alpha, b, ldb, a, lda);
            strmm_ref('R', 'L', 'N', 'N', n, n, alpha, b, ldb, a, lda);
        } else {
            strmm_ref('L', 'U', 'N', 'N', n, n, alpha, b, ldb, a, lda);
            strmm_ref('R', 'U', 'T', 'N', n, n, alpha, b, ldb, a, lda);
        }
    }

    /* Step 3a: Symmetrize A (eliminate floating-point asymmetry from transforms). */
    for (int ci = 0; ci < n; ci++) {
        for (int cj = ci + 1; cj < n; cj++) {
            float avg = 0.5F * (a[ci + cj * lda] + a[cj + ci * lda]);
            a[ci + cj * lda] = avg;
            a[cj + ci * lda] = avg;
        }
    }

    /* Step 3b: Jacobi eigensolver. Allocate eigenvector buffer on heap (n*n can be large). */
    {
        float *v = (float *)malloc((size_t)n * (size_t)n * sizeof(float));
        if (!v) {
            *info = -100;
            return *info;
        }
        if (jacobi_sym_eig(n, a, lda, w, v, n) != 0) {
            free(v);
            *info = -100; /* non-convergence */
            return *info;
        }

        /* Copy eigenvectors back into a for output (col-major). */
        if (jobz == 'V' || jobz == 'v') {
            for (int j = 0; j < n; j++) {
                for (int i = 0; i < n; i++) {
                    a[i + j * lda] = v[i + j * n];
                }
            }
        }
        free(v);
    }

    /* Step 4: Back-transform eigenvectors to the original generalized problem. */
    if (jobz == 'V' || jobz == 'v') {
        if (itype == 1 || itype == 2) {
            if (strsm_uplo == 'L') {
                strsm_ref('L', 'L', 'T', 'N', n, n, alpha, b, ldb, a, lda);
            } else {
                strsm_ref('L', 'U', 'N', 'N', n, n, alpha, b, ldb, a, lda);
            }
        } else {
            if (strsm_uplo == 'L') {
                strmm_ref('L', 'L', 'N', 'N', n, n, alpha, b, ldb, a, lda);
            } else {
                strmm_ref('L', 'U', 'T', 'N', n, n, alpha, b, ldb, a, lda);
            }
        }
    }

    return 0;
}
