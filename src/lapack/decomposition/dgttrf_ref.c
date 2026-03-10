/**
 * dgttrf_ref.c - LU factorization of general tridiagonal matrix (double precision)
 *
 * Factorizes A = L*U for tridiagonal A using Gaussian elimination without
 * partial pivoting (Thomas method).  dl[] stores multipliers, du2[] is zero
 * (no fill-in), ipiv[i] = i+1 (1-based, no row swaps).
 */

#include <math.h>

int dgttrf_ref(int n, double *dl, double *d, double *du, double *du2, int *ipiv, int *info) {
    *info = 0;

    if (n < 0) { *info = -1; return -1; }
    if (n == 0) return 0;

    for (int i = 0; i < n - 2; ++i)
        du2[i] = 0.0;

    for (int i = 0; i < n; ++i)
        ipiv[i] = i + 1;

    for (int i = 0; i < n - 1; ++i) {
        if (d[i] == 0.0) {
            *info = i + 1;
            return 0;
        }
        double fact = dl[i] / d[i];
        dl[i]     = fact;
        d[i + 1] -= fact * du[i];
    }

    if (d[n - 1] == 0.0)
        *info = n;

    return 0;
}
