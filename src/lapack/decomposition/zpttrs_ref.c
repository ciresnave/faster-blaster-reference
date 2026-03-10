/**
 * zpttrs_ref.c - Solves HPD tridiagonal system using L*D*L^H factors from ZPTTRF
 *                (complex double precision).
 *
 * Solves A * X = B where A = L*D*L^H was factored by zpttrf_ref.
 * d[] holds real diagonal of D; e[] holds complex subdiagonal of L (= conj(e_orig)/d).
 *
 * Parameters:
 *   uplo   - 'U' or 'L' (both handled identically; stored in L convention)
 *   n      - order of matrix A
 *   nrhs   - number of right-hand sides
 *   d      - real diagonal of D from PTTRF (length n)
 *   e      - complex subdiagonal of L from PTTRF (length n-1)
 *   b      - on entry: n×nrhs RHS (complex); on exit: solution X (column-major)
 *   ldb    - leading dimension of B (>= n)
 *   info   - 0 on success; -i for invalid i-th argument
 */

#include "../include/complex_math_builtins.h"

typedef double _Complex cdouble;

int zpttrs_ref(char uplo, int n, int nrhs, const double *d, const cdouble *e,
               cdouble *b, int ldb, int *info) {
    (void)uplo;
    *info = 0;

    if (n < 0)    { *info = -2; return -1; }
    if (nrhs < 0) { *info = -3; return -1; }
    if (ldb < n)  { *info = -7; return -1; }
    if (n == 0 || nrhs == 0) { return 0; }

    for (int j = 0; j < nrhs; ++j) {
        cdouble *bj = b + (long)j * (long)ldb;

        /* Forward substitution: solve L * y = b */
        for (int i = 1; i < n; ++i) {
            bj[i] -= e[i - 1] * bj[i - 1];
        }

        /* Diagonal solve: b[i] /= d[i]  (d is real) */
        for (int i = 0; i < n; ++i) {
            bj[i] = bj[i] / d[i];
        }

        /* Backward substitution: solve L^H * x = y */
        for (int i = n - 2; i >= 0; --i) {
            bj[i] -= conj(e[i]) * bj[i + 1];
        }
    }

    return 0;
}
