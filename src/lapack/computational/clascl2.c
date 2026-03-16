#include <blas_reference.h>

/*
 * CLASCL2 - Multiply an M-by-N matrix X by diagonal matrix diag(d(1),...,d(n))
 * from the right: X_ij := d_j * X_ij
 */
LAPACK_KERNEL FBR_EXPORT void clascl2_(int *m, int *n, float *d,
                                        float _Complex *x, int *ldx) {
    const int mv = *m, nv = *n, ldxv = *ldx;
    for (int j = 0; j < nv; j++) {
        float dj = d[j];
        for (int i = 0; i < mv; i++) {
            x[i + (ptrdiff_t)j * ldxv] = x[i + (ptrdiff_t)j * ldxv] * dj;
        }
    }
}
