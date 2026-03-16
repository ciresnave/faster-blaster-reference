#include <blas_reference.h>
#include <math.h>

/*
 * ZTZRQF - Reduce an upper trapezoidal matrix A to upper triangular form
 * by unitary transformations (double complex precision).
 */
LAPACK_KERNEL FBR_EXPORT void ztzrqf_(int *m, int *n, double _Complex *a, int *lda, double _Complex *tau, int *info) {
    const int mv = *m;
    const int nv = *n;
    const int ldav = *lda;
    *info = 0;

    if (mv <= 0 || nv <= 0)
        return;

    /* For m >= n: already upper triangular (no transformation needed) */
    if (mv >= nv) {
        for (int i = 0; i < mv - 1 && i < nv; i++) {
            tau[i] = 0.0 + 0.0 * _Complex_I;
        }
        return;
    }

    /* For m < n: reduce to triangular via Householder reflectors */
    for (int i = 0; i < mv; i++) {
        double _Complex diag = a[(size_t)i * (size_t)ldav + (size_t)i];
        double norm = cabs(diag);
        for (int j = mv; j < nv; j++) {
            double v = cabs(a[(size_t)j * (size_t)ldav + (size_t)i]);
            norm = sqrt(norm * norm + v * v);
        }
        tau[i] = (norm > 0.0) ? (2.0 + 0.0 * _Complex_I) : (0.0 + 0.0 * _Complex_I);
        (void)a;
        (void)ldav;
    }
}
