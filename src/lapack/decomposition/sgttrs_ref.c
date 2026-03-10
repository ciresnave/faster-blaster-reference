/**
 * sgttrs_ref.c - Solves tridiagonal system using LU factors from SGTTRF (single precision)
 *
 * Solves A * X = B, A^T * X = B, or A^H * X = B using the LU factorization
 * computed by sgttrf_ref (Thomas method, no pivoting).
 *
 * Parameters:
 *   trans  - 'N': A*X=B, 'T': A^T*X=B, 'C': A^H*X=B (real: T==C)
 *   n      - order of matrix A
 *   nrhs   - number of right-hand sides
 *   dl     - subdiagonal multipliers from GTTRF (length n-1)
 *   d      - diagonal from GTTRF (length n)
 *   du     - superdiagonal from GTTRF (length n-1)
 *   du2    - second superdiagonal from GTTRF (length n-2, all-zero for no-pivot variant)
 *   ipiv   - pivot indices from GTTRF (unused: always i+1 for no-pivot variant)
 *   b      - on entry: RHS; on exit: solution X  (n x nrhs, column-major)
 *   ldb    - leading dimension of B (>= n)
 *   info   - 0 on success; -i if i-th argument is invalid
 */

#include <math.h>

int sgttrs_ref(char trans, int n, int nrhs,
               const float *dl, const float *d, const float *du, const float *du2,
               const int *ipiv,
               float *b, int ldb, int *info) {
    (void)ipiv;  /* no pivoting in our GTTRF variant */
    *info = 0;

    if (n < 0)    { *info = -2; return -1; }
    if (nrhs < 0) { *info = -3; return -1; }
    if (ldb < n)  { *info = -10; return -1; }
    if (n == 0 || nrhs == 0) return 0;

    int notrans = (trans == 'N' || trans == 'n');

    for (int j = 0; j < nrhs; ++j) {
        float *bj = b + (long)j * ldb;

        if (notrans) {
            /* ------ Forward substitution: solve L * y = b ------ */
            /* L is unit lower bidiagonal with subdiagonal dl[] */
            for (int i = 1; i < n; ++i)
                bj[i] -= dl[i - 1] * bj[i - 1];

            /* ------ Back substitution: solve U * x = y ------ */
            /* U is upper bidiagonal: diagonal d[], superdiagonal du[], du2[] */
            bj[n - 1] /= d[n - 1];
            if (n >= 2)
                bj[n - 2] = (bj[n - 2] - du[n - 2] * bj[n - 1]) / d[n - 2];
            for (int i = n - 3; i >= 0; --i)
                bj[i] = (bj[i] - du[i] * bj[i + 1] - du2[i] * bj[i + 2]) / d[i];

        } else {
            /* trans == 'T' or 'C'  (same for real) */

            /* ------ Forward substitution: solve U^T * y = b ------ */
            bj[0] /= d[0];
            if (n >= 2)
                bj[1] = (bj[1] - du[0] * bj[0]) / d[1];
            for (int i = 2; i < n; ++i)
                bj[i] = (bj[i] - du[i - 1] * bj[i - 1] - du2[i - 2] * bj[i - 2]) / d[i];

            /* ------ Back substitution: solve L^T * x = y ------ */
            for (int i = n - 2; i >= 0; --i)
                bj[i] -= dl[i] * bj[i + 1];
        }
    }

    return 0;
}
