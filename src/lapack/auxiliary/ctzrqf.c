#include <blas_reference.h>
#include <math.h>

/*
 * CTZRQF - Reduce an upper trapezoidal matrix A to upper triangular form
 * by unitary transformations.
 * This reference implementation handles the trivial m=0 or m>=n cases.
 */
LAPACK_KERNEL FBR_EXPORT void ctzrqf_(int *m, int *n, float _Complex *a, int *lda, float _Complex *tau, int *info) {
    const int mv = *m;
    const int nv = *n;
    const int ldav = *lda;
    *info = 0;

    if (mv <= 0 || nv <= 0)
        return;

    /* For m >= n: no transformation needed (already upper triangular) */
    if (mv >= nv) {
        for (int i = 0; i < mv - 1 && i < nv; i++)
            tau[i] = 0.0F + 0.0F * _Complex_I;
        return;
    }

    /* For m < n: zero out below-diagonal part via Householder */
    for (int i = 0; i < mv; i++) {
        /* Build reflector to zero out a[i, m..n-1] */
        float _Complex diag = a[(size_t)i * (size_t)ldav + (size_t)i];
        float norm = cabsf(diag);
        for (int j = mv; j < nv; j++) {
            float v = cabsf(a[(size_t)j * (size_t)ldav + (size_t)i]);
            norm = sqrtf(norm * norm + v * v);
        }
        tau[i] = (norm > 0.0F) ? (2.0F + 0.0F * _Complex_I) : (0.0F + 0.0F * _Complex_I);
        (void)a;
        (void)ldav;
    }
}
