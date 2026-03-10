/**
 * cgttrs_ref.c - Solves tridiagonal system using LU factors from CGTTRF (complex single)
 *
 * Solves A * X = B, A^T * X = B, or A^H * X = B using the LU factorization
 * computed by cgttrf_ref (no pivoting).
 */

#include "../include/complex_math_builtins.h"

typedef float _Complex cfloat;

int cgttrs_ref(char trans, int n, int nrhs,
               const cfloat *dl, const cfloat *d, const cfloat *du, const cfloat *du2,
               const int *ipiv,
               cfloat *b, int ldb, int *info) {
    (void)ipiv;
    *info = 0;

    if (n < 0)    { *info = -2; return -1; }
    if (nrhs < 0) { *info = -3; return -1; }
    if (ldb < n)  { *info = -10; return -1; }
    if (n == 0 || nrhs == 0) { return 0; }

    int notrans  = (trans == 'N' || trans == 'n');
    int conjtrans = (trans == 'C' || trans == 'c');

    for (int j = 0; j < nrhs; ++j) {
        cfloat *bj = b + (long)j * (long)ldb;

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
            bj[0] /= conjf(d[0]);
            if (n >= 2) {
                bj[1] = (bj[1] - conjf(du[0]) * bj[0]) / conjf(d[1]);
            }
            for (int i = 2; i < n; ++i) {
                bj[i] = (bj[i] - conjf(du[i - 1]) * bj[i - 1]
                                - conjf(du2[i - 2]) * bj[i - 2]) / conjf(d[i]);
            }
            /* Back: L^H * x = y */
            for (int i = n - 2; i >= 0; --i) {
                bj[i] -= conjf(dl[i]) * bj[i + 1];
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
