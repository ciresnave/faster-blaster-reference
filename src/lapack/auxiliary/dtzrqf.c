#include <blas_reference.h>
#include <math.h>
/* dtzrqf - deprecated RZ factorization (superseded by dtzrzf)
 * Computes A = [ R  0 ] * Z where Z is orthogonal.
 * For each of the m rows, applies a Householder reflector to zero out
 * columns m+1..n, storing the reflector scalar in tau[i].
 */
FBR_EXPORT void dtzrqf_(int *m, int *n, double *a, int *lda, double *tau, int *info) {
    int mm = *m, nn = *n, ldav = *lda;
    int i, j;
    *info = 0;
    if (mm < 0) {
        *info = -1;
        return;
    }
    if (nn < mm) {
        *info = -2;
        return;
    }
    if (ldav < (mm > 1 ? mm : 1)) {
        *info = -4;
        return;
    }
    for (i = mm - 1; i >= 0; i--) {
        /* Row i: apply Householder to zero out a[i, i+1..n-1] */
        int tail = nn - (i + 1); /* number of elements to zero out */
        if (tail <= 0) {
            tau[i] = 0.0;
            continue;
        }
        /* compute norm of the tail part */
        double norm2 = 0.0;
        for (j = i + 1; j < nn; j++) {
            double v = a[(long)i * ldav + j];
            norm2 += v * v;
        }
        if (norm2 == 0.0) {
            tau[i] = 0.0;
            continue;
        }
        double alpha = a[(long)i * ldav + i];
        double norm = sqrt(norm2 + (alpha * alpha));
        double beta = (alpha >= 0.0) ? -norm : norm;
        tau[i] = (beta - alpha) / beta;
        double scale = alpha - beta;
        for (j = i + 1; j < nn; j++) {
            a[(long)i * ldav + j] /= scale;
        }
        a[(long)i * ldav + i] = beta;
    }
}

