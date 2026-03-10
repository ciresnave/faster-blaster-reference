/**
 * sgttrf_ref.c - LU factorization of general tridiagonal matrix (single precision)
 *
 * Computes the LU factorization of A = L*U where A is n×n tridiagonal.
 * Algorithm: Gaussian elimination without pivoting (Thomas method).
 * The multipliers are stored back into dl[].
 * du2[] receives fill-in entries (zero for no-pivoting variant).
 * ipiv[i] = i+1  (1-based: no row swaps).
 */

#include <math.h>

int sgttrf_ref(int n, float *dl, float *d, float *du, float *du2, int *ipiv, int *info) {
    *info = 0;

    if (n < 0) { *info = -1; return -1; }
    if (n == 0) return 0;

    /* Initialise du2 to zero (no fill-in for the no-pivoting variant) */
    for (int i = 0; i < n - 2; ++i)
        du2[i] = 0.0f;

    /* Identity permutation (1-based, no swaps) */
    for (int i = 0; i < n; ++i)
        ipiv[i] = i + 1;

    /* Forward elimination */
    for (int i = 0; i < n - 1; ++i) {
        if (d[i] == 0.0f) {
            *info = i + 1;   /* singular at step i+1 */
            return 0;
        }
        float fact = dl[i] / d[i];
        dl[i]     = fact;            /* store multiplier */
        d[i + 1] -= fact * du[i];   /* update diagonal */
        /* du2[i] stays 0 — no fill-in without pivoting */
    }

    if (d[n - 1] == 0.0f)
        *info = n;

    return 0;
}
