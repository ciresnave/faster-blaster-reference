/**
 * cgttrf_ref.c - LU factorization of complex general tridiagonal matrix (complex single)
 *
 * Factorizes A = L*U for complex tridiagonal A (no pivoting).
 * Uses Thomas method (Gaussian elimination without pivoting).
 * Multipliers stored back into dl[]; du2[] filled with zeros (no fill-in).
 * ipiv[i] = i+1 (1-based, no row swaps).
 */

#include "../include/complex_math_builtins.h"

typedef float _Complex cfloat;

int cgttrf_ref(int n, cfloat *dl, cfloat *d, cfloat *du, cfloat *du2, int *ipiv, int *info) {
    *info = 0;

    if (n < 0) { *info = -1; return -1; }
    if (n == 0) return 0;

    /* Initialise du2 to zero (no fill-in for the no-pivoting variant) */
    for (int i = 0; i < n - 2; ++i)
        du2[i] = __builtin_complex(0.0, 0.0);

    /* Identity permutation (1-based, no swaps) */
    for (int i = 0; i < n; ++i)
        ipiv[i] = i + 1;

    /* Forward elimination */
    for (int i = 0; i < n - 1; ++i) {
        if (cabsf(d[i]) == 0.0f) {
            *info = i + 1;   /* singular at step i+1 */
            return 0;
        }
        cfloat fact = dl[i] / d[i];
        dl[i]     = fact;
        d[i + 1] -= fact * du[i];
        /* du2[i] stays 0 — no fill-in without pivoting */
    }

    if (cabsf(d[n - 1]) == 0.0f)
        *info = n;

    return 0;
}
