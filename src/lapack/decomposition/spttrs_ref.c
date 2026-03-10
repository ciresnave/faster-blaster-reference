/**
 * spttrs_ref.c - Solves SPD tridiagonal system using L*D*L^T factors from SPTTRF
 *                (single precision).
 *
 * Solves A * X = B where A = L*D*L^T was factored by spttrf_ref.
 * Uses three sweeps: forward (L), diagonal (D), backward (L^T).
 *
 * Parameters:
 *   n      - order of matrix A
 *   nrhs   - number of right-hand sides
 *   d      - real diagonal of D from PTTRF (length n)
 *   e      - off-diagonal of L from PTTRF (length n-1, = e_orig[i]/d[i])
 *   b      - on entry: n×nrhs RHS; on exit: solution X (column-major)
 *   ldb    - leading dimension of B (>= n)
 *   info   - 0 on success; -i for invalid i-th argument
 */

#include <math.h>

int spttrs_ref(int n, int nrhs, const float *d, const float *e,
               float *b, int ldb, int *info) {
    *info = 0;

    if (n < 0)    { *info = -1; return -1; }
    if (nrhs < 0) { *info = -2; return -1; }
    if (ldb < n)  { *info = -6; return -1; }
    if (n == 0 || nrhs == 0) { return 0; }

    for (int j = 0; j < nrhs; ++j) {
        float *bj = b + (long)j * (long)ldb;

        /* Forward substitution: solve L * y = b */
        /* L is unit lower bidiagonal with subdiagonal e[] */
        for (int i = 1; i < n; ++i) {
            bj[i] -= e[i - 1] * bj[i - 1];
        }

        /* Diagonal solve: y[i] /= d[i] */
        for (int i = 0; i < n; ++i) {
            bj[i] /= d[i];
        }

        /* Backward substitution: solve L^T * x = y */
        /* L^T is unit upper bidiagonal with superdiagonal e[] */
        for (int i = n - 2; i >= 0; --i) {
            bj[i] -= e[i] * bj[i + 1];
        }
    }

    return 0;
}
