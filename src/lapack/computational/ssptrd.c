#include <blas_reference.h>
#include <math.h>

/* SSPTRD - Reduce real symmetric packed matrix to tridiagonal form. */
LAPACK_KERNEL FBR_EXPORT void ssptrd_(char *uplo, int *n, float *ap,
                                       float *d, float *e, float *tau, int *info) {
    const int nv    = *n;
    const int upper = (uplo[0] == 'U' || uplo[0] == 'u');
    *info = 0;

    if (upper) {
        /* AP upper packed: ap[i + j*(j+1)/2] = A[i,j] for 0<=i<=j */
        for (int j = 0; j < nv; j++) {
            d[j] = ap[(size_t)j * (size_t)(j + 1) / 2 + (size_t)j];
        }
        for (int j = 0; j < nv - 1; j++) {
            /* superdiagonal = ap[j + (j+1)*(j+2)/2] = A[j, j+1] */
            e[j] = ap[(size_t)j + (size_t)(j + 1) * (size_t)(j + 2) / 2];
            e[j] = fabsf(e[j]);
            tau[j] = 0.0F;
        }
    } else {
        /* AP lower packed: column-major, diagonal first in each column */
        size_t base = 0;
        for (int j = 0; j < nv; j++) {
            d[j] = ap[base];
            if (j < nv - 1) {
                e[j] = fabsf(ap[base + 1]);
                tau[j] = 0.0F;
            }
            base += (size_t)(nv - j);
        }
    }
}
