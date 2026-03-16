#include <blas_reference.h>
#include <math.h>

/* SLASCL2 - Scale each column j of M-by-N matrix X by d[j]: X_ij := d[j] * X_ij */
LAPACK_KERNEL FBR_EXPORT void slascl2_(int *m, int *n, float *d, float *x, int *ldx) {
    const int mv = *m;
    const int nv = *n;
    const int ldxv = *ldx;
    for (int j = 0; j < nv; j++) {
        float dj = d[j];
        for (int i = 0; i < mv; i++) {
            x[(size_t)j * (size_t)ldxv + (size_t)i] *= dj;
        }
    }
}
