/**
 * zgttrs_ref.c - Solves tridiagonal system using LU factors from ZGTTRF (complex double)
 *
 * Solves A * X = B, A^T * X = B, or A^H * X = B using the LU factorization
 * computed by zgttrf_ref (no pivoting).
 */

#include "../include/complex_math_builtins.h"

typedef double _Complex cdouble;

int zgttrs_ref(char trans, int n, int nrhs,
               const cdouble *dl, const cdouble *d, const cdouble *du, const cdouble *du2,
               const int *ipiv,
               cdouble *b, int ldb, int *info) {
    (void)ipiv;
    *info = 0;

    if (n < 0)    { *info = -2; return -1; }
    if (nrhs < 0) { *info = -3; return -1; }
    if (ldb < n)  { *info = -10; return -1; }
    if (n == 0 || nrhs == 0) { return 0; }

    int notrans   = (trans == 'N' || trans == 'n');
    int conjtrans = (trans == 'C' || trans == 'c');

    for (int j = 0; j < nrhs; ++j) {
        cdouble *bj = b + (long)j * (long)ldb;

        if (notrans) {
            /* Forward substitution: L * y = b */
            for (int i = 1; i < n; ++i) {
                bj[i] -= dl[i - 1] * bj[i - 1];
            }
            /* Back substitution: U * x = y */
            bj[n - 1] /= d[n - 1];
            if (n >= 2) {
                bj[n - 2] = (bj[n - 2] - du[n - 2] * bj[n - 1]) / d[n - 2];
            }
            for (int i = n - 3; i >= 0; --i) {
                bj[i] = (bj[i] - du[i] * bj[i + 1] - du2[i] * bj[i + 2]) / d[i];
            }
        } else if (conjtrans) {
            /* trans == 'C': solve A^H * x = b */
            /* Forward: U^H * y = b */
            bj[0] /= conj(d[0]);
            if (n >= 2) {
                bj[1] = (bj[1] - conj(du[0]) * bj[0]) / conj(d[1]);
            }
            for (int i = 2; i < n; ++i) {
                bj[i] = (bj[i] - conj(du[i - 1]) * bj[i - 1]
                                - conj(du2[i - 2]) * bj[i - 2]) / conj(d[i]);
            }
            /* Back: L^H * x = y */
            for (int i = n - 2; i >= 0; --i) {
                bj[i] -= conj(dl[i]) * bj[i + 1];
            }
        } else {
            /* trans == 'T': solve A^T * x = b */
            /* Forward: U^T * y = b */
            bj[0] /= d[0];
            if (n >= 2) {
                bj[1] = (bj[1] - du[0] * bj[0]) / d[1];
            }
            for (int i = 2; i < n; ++i) {
                bj[i] = (bj[i] - du[i - 1] * bj[i - 1] - du2[i - 2] * bj[i - 2]) / d[i];
            }
            /* Back: L^T * x = y */
            for (int i = n - 2; i >= 0; --i) {
                bj[i] -= dl[i] * bj[i + 1];
            }
        }
    }

    return 0;
}
