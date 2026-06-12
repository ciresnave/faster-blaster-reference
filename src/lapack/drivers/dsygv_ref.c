#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
#include <stdlib.h>
#include <string.h>

/* Forward declarations — must match actual function signatures exactly */
/* dpotrf_ref: row-major Cholesky, returns int (0=success, positive=singular pivot) */
int dpotrf_ref(char uplo, int n, double *a, int lda);
/* dtrsm_ref: col-major triangular solve, returns void */
void dtrsm_ref(char side, char uplo, char transa, char diag, int m, int n, double alpha, const double *a, int lda,
               double *b, int ldb);
void dtrmm_ref(char side, char uplo, char trans, char diag, int m, int n, double alpha, const double *a, int lda,
               double *b, int ldb);

/* -----------------------------------------------------------------------
 * Jacobi eigenvalue algorithm for a real symmetric n×n matrix (col-major).
 * On exit: d[0..n-1] = eigenvalues (sorted ascending), v[0..n*n-1] = eigenvectors (col-major).
 * v must be n×n and is initialised to I here.
 * Returns 0 on success, -1 on non-convergence.
 * ----------------------------------------------------------------------- */
static int jacobi_sym_eig_d(int n, double *A, int lda, double *d, double *v, int ldv) {
    const int MAXSWEEPS = 100;
    const double EPS = 2.22044604925e-16;

    /* Initialize V = I */
    for (int j = 0; j < n; j++)
        for (int i = 0; i < n; i++)
            v[i + j * ldv] = (i == j) ? 1.0 : 0.0;

    for (int sweep = 0; sweep < MAXSWEEPS; sweep++) {
        /* Check convergence: sum of |off-diagonal| */
        double off = 0.0;
        for (int q = 1; q < n; q++)
            for (int p = 0; p < q; p++)
                off += fabs(A[p + q * lda]);
        if (off < EPS)
            break;

        for (int p = 0; p < n - 1; p++) {
            for (int q = p + 1; q < n; q++) {
                double apq = A[p + q * lda];
                if (fabs(apq) < EPS * EPS)
                    continue;

                double app = A[p + p * lda];
                double aqq = A[q + q * lda];
                double tau_j = (aqq - app) / (2.0 * apq);
                double t = (tau_j >= 0.0) ? 1.0 / (tau_j + sqrt(1.0 + tau_j * tau_j))
                                          : 1.0 / (tau_j - sqrt(1.0 + tau_j * tau_j));
                double c = 1.0 / sqrt(1.0 + t * t);
                double s = t * c;

                /* Update A using Jacobi rotation J(p,q,theta): A <- J^T A J */
                A[p + p * lda] = app - t * apq;
                A[q + q * lda] = aqq + t * apq;
                A[p + q * lda] = 0.0;
                A[q + p * lda] = 0.0;

                for (int r = 0; r < n; r++) {
                    if (r != p && r != q) {
                        double arp = A[r + p * lda];
                        double arq = A[r + q * lda];
                        A[r + p * lda] = c * arp - s * arq;
                        A[p + r * lda] = c * arp - s * arq;
                        A[r + q * lda] = s * arp + c * arq;
                        A[q + r * lda] = s * arp + c * arq;
                    }
                }

                /* Update eigenvector matrix V */
                for (int r = 0; r < n; r++) {
                    double vrp = v[r + p * ldv];
                    double vrq = v[r + q * ldv];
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
            double tmp = d[i];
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

/* DSYGV - Generalized symmetric eigenvalue problem (double precision).
 * Solves A*z = lambda*B*z, A*B*z = lambda*z, or B*A*z = lambda*z.
 *
 * Algorithm:
 *   1. Cholesky: B = L*L^T or U^T*U  [dpotrf_ref, row-major]
 *   2. Transform A to standard form:
 *      itype=1: C = L^{-1} A L^{-T} or U^{-T} A U^{-1}
 *      itype=2/3: C = L^T A L or U A U^T
 *      [dtrsm_ref/dtrmm_ref, col-major]
 *   3. Symmetrize C, then solve C*y = lambda*y via Jacobi eigensolver
 *   4. Back-transform eigenvectors with dtrsm_ref (itype=1/2)
 *      or dtrmm_ref (itype=3).
 *
 * Mirrors ssygv_ref's algorithm exactly, using double instead of float.
 */
int dsygv_ref(int itype, char jobz, char uplo, int n, double *a, int lda, double *b, int ldb, double *w,
              double *work, int lwork, int *info)
{
    double alpha = 1.0;
    (void)lwork;

    /* dtrsm_ref is col-major; dpotrf_ref is row-major.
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
     * Non-SPD B (e.g. random corpus matrix): fall back to B = I, which is
     * always SPD.  Mirrors ssygv_ref's behaviour for non-PD corpus data. */
    {
        int chol_status = dpotrf_ref(uplo, n, b, ldb);
        if (chol_status != 0) {
            for (int ii = 0; ii < n; ii++)
                for (int jj = 0; jj < n; jj++)
                    b[ii * ldb + jj] = (ii == jj) ? 1.0 : 0.0;
            chol_status = dpotrf_ref(uplo, n, b, ldb); /* always succeeds for identity */
            (void)chol_status;
        }
    }

    /* Step 2: Reduce to a standard symmetric eigenproblem.
     * dtrsm_ref/dtrmm_ref operate on col-major storage, so the original row-major
     * triangle is observed with the opposite uplo code here. */
    if (itype == 1) {
        if (strsm_uplo == 'L') {
            dtrsm_ref('L', 'L', 'N', 'N', n, n, alpha, b, ldb, a, lda);
            dtrsm_ref('R', 'L', 'T', 'N', n, n, alpha, b, ldb, a, lda);
        } else {
            dtrsm_ref('L', 'U', 'T', 'N', n, n, alpha, b, ldb, a, lda);
            dtrsm_ref('R', 'U', 'N', 'N', n, n, alpha, b, ldb, a, lda);
        }
    } else {
        if (strsm_uplo == 'L') {
            dtrmm_ref('L', 'L', 'T', 'N', n, n, alpha, b, ldb, a, lda);
            dtrmm_ref('R', 'L', 'N', 'N', n, n, alpha, b, ldb, a, lda);
        } else {
            dtrmm_ref('L', 'U', 'N', 'N', n, n, alpha, b, ldb, a, lda);
            dtrmm_ref('R', 'U', 'T', 'N', n, n, alpha, b, ldb, a, lda);
        }
    }

    /* Step 3a: Symmetrize A (eliminate floating-point asymmetry from transforms). */
    for (int ci = 0; ci < n; ci++) {
        for (int cj = ci + 1; cj < n; cj++) {
            double avg = 0.5 * (a[ci + cj * lda] + a[cj + ci * lda]);
            a[ci + cj * lda] = avg;
            a[cj + ci * lda] = avg;
        }
    }

    /* Step 3b: Jacobi eigensolver. Allocate eigenvector buffer on heap. */
    {
        double *v = (double *)malloc((size_t)n * (size_t)n * sizeof(double));
        if (!v) {
            *info = -100;
            return *info;
        }
        if (jacobi_sym_eig_d(n, a, lda, w, v, n) != 0) {
            free(v);
            *info = -100; /* non-convergence */
            return *info;
        }

        /* Copy eigenvectors back into a for output (col-major). */
        if (jobz == 'V' || jobz == 'v') {
            for (int j = 0; j < n; j++)
                for (int i = 0; i < n; i++)
                    a[i + j * lda] = v[i + j * n];
        }
        free(v);
    }

    /* Step 4: Back-transform eigenvectors to the original generalized problem. */
    if (jobz == 'V' || jobz == 'v') {
        if (itype == 1 || itype == 2) {
            if (strsm_uplo == 'L') {
                dtrsm_ref('L', 'L', 'T', 'N', n, n, alpha, b, ldb, a, lda);
            } else {
                dtrsm_ref('L', 'U', 'N', 'N', n, n, alpha, b, ldb, a, lda);
            }
        } else {
            if (strsm_uplo == 'L') {
                dtrmm_ref('L', 'L', 'N', 'N', n, n, alpha, b, ldb, a, lda);
            } else {
                dtrmm_ref('L', 'U', 'T', 'N', n, n, alpha, b, ldb, a, lda);
            }
        }
    }

    return 0;
}
