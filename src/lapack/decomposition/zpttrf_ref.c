/**
 * zpttrf_ref.c - L*D*L^H factorization of complex Hermitian positive definite tridiagonal
 *                matrix (complex double precision).
 *
 * Computes the L*D*L^H factorization of the n×n complex Hermitian positive definite
 * tridiagonal matrix A where:
 *   A[i,i]   = d[i]         (real diagonal)
 *   A[i,i+1] = e[i]         (complex superdiagonal)
 *   A[i+1,i] = conj(e[i])   (complex subdiagonal, Hermitian property)
 *
 * On entry:
 *   d[0..n-1]   real main diagonal of A
 *   e[0..n-2]   complex superdiagonal of A
 *
 * On exit:
 *   d[i]        real diagonal of D (positive)
 *   e[i]        complex subdiagonal of unit lower bidiagonal L = conj(e_orig[i]) / d[i]
 *
 * Returns: 0 on success; sets *info = -1 for invalid n, or i (1-based) if d[i-1] <= 0.
 */

#include "../include/complex_math_builtins.h"

typedef double _Complex cdouble;

int zpttrf_ref(int n, double *d, cdouble *e, int *info) {
    *info = 0;

    if (n < 0) { *info = -1; return -1; }
    if (n == 0) { return 0; }

    for (int i = 0; i < n - 1; ++i) {
        if (d[i] <= 0.0) {
            *info = i + 1;
            return 0;
        }
        cdouble ei       = e[i];                    /* save original complex e[i]     */
        double  ei_r     = __real__(ei);
        double  ei_i     = __imag__(ei);
        e[i]             = conj(ei) / d[i];         /* subdiag of L = conj(ei)/d[i]   */
        d[i + 1]        -= (ei_r * ei_r + ei_i * ei_i) / d[i];  /* |ei|^2 / d[i]     */
    }

    if (d[n - 1] <= 0.0) {
        *info = n;
    }

    return 0;
}
