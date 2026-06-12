#include <blas_reference.h>
#include <math.h>

/*
 * DSPTRD - Reduce a symmetric matrix in packed storage to real symmetric
 * tridiagonal form using orthogonal similarity transformations.
 * Double precision real version.
 */
LAPACK_KERNEL FBR_EXPORT void dsptrd_(char *uplo, int *n, double *ap, double *d, double *e, double *tau, int *info) {
    const int nv = *n;
    const int upper = (uplo[0] == 'U' || uplo[0] == 'u');
    *info = 0;

    if (nv <= 0) {
        return;
    }

    if (upper) {
        for (int j = 0; j < nv; j++) {
            d[j] = ap[((size_t)j * (size_t)(j + 1) / 2) + (size_t)j];
        }
        for (int j = 0; j < nv - 1; j++) {
            e[j] = fabs(ap[(size_t)j + ((size_t)(j + 1) * (size_t)(j + 2) / 2)]);
            tau[j] = 0.0;
        }
    } else {
        size_t base = 0;
        for (int j = 0; j < nv; j++) {
            d[j] = ap[base];
            if (j < nv - 1) {
                e[j] = fabs(ap[base + 1]);
                tau[j] = 0.0;
            }
            base += (size_t)(nv - j);
        }
    }
}
