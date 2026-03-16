#include <blas_reference.h>
#include <math.h>

/* ZLASCL2 - Diagonal scaling of a double complex matrix. */
LAPACK_KERNEL FBR_EXPORT void zlascl2_(int *m, int *n, double *d,
                                        double _Complex *x, int *ldx) {
    const int mv   = *m;
    const int nv   = *n;
    const int ldxv = *ldx;
    for (int j = 0; j < nv; j++) {
        double scale = d[j];
        for (int i = 0; i < mv; i++)
            x[(size_t)j * (size_t)ldxv + (size_t)i] *= scale;
    }
}
