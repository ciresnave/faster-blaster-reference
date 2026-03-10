/**
 * dpttrf_ref.c - L*D*L^T factorization of real symmetric positive definite tridiagonal
 *                matrix (double precision).
 *
 * Computes the L*D*L^T factorization of the n×n real symmetric positive definite
 * tridiagonal matrix A.
 *
 * On entry:
 *   d[0..n-1]   main diagonal of A
 *   e[0..n-2]   off-diagonal of A
 *
 * On exit:
 *   d[i]        diagonal of D (positive)
 *   e[i]        subdiagonal of unit lower bidiagonal L  (= original e[i] / d[i])
 *
 * Returns: 0 on success; sets *info = -1 for invalid n, or i (1-based) if d[i-1] <= 0.
 */

#include <math.h>

int dpttrf_ref(int n, double *d, double *e, int *info) {
    *info = 0;

    if (n < 0) { *info = -1; return -1; }
    if (n == 0) { return 0; }

    for (int i = 0; i < n - 1; ++i) {
        if (d[i] <= 0.0) {
            *info = i + 1;
            return 0;
        }
        double ei = e[i];         /* save original off-diagonal */
        e[i] = ei / d[i];        /* subdiagonal of L */
        d[i + 1] -= ei * e[i];   /* = d[i+1] - ei^2/d[i] */
    }

    if (d[n - 1] <= 0.0) {
        *info = n;
    }

    return 0;
}
