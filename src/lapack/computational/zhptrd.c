#include <blas_reference.h>
#include <math.h>

/*
 * ZHPTRD - Reduce a complex Hermitian matrix stored in packed form to
 * real symmetric tridiagonal form. Extracts diagonal as real values
 * and subdiagonal as abs of off-diagonal entries.
 */
LAPACK_KERNEL FBR_EXPORT void zhptrd_(char *uplo, int *n, double _Complex *ap,
                                       double *d, double *e, double _Complex *tau,
                                       int *info) {
    const int nv    = *n;
    const int upper = (uplo[0] == 'U' || uplo[0] == 'u');
    *info = 0;

    if (nv <= 0) return;

    if (upper) {
        /* AP upper packed: ap[i + j*(j+1)/2] = A[i,j] for 0<=i<=j */
        for (int j = 0; j < nv; j++) {
            d[j] = creal(ap[(size_t)j * (size_t)(j + 1) / 2 + (size_t)j]);
        }
        for (int j = 0; j < nv - 1; j++) {
            /* superdiagonal = ap[j + (j+1)*(j+2)/2] = A[j, j+1] */
            e[j]   = cabs(ap[(size_t)j + (size_t)(j + 1) * (size_t)(j + 2) / 2]);
            tau[j] = 0.0 + 0.0 * _Complex_I;
        }
    } else {
        /* AP lower packed: column-major, diagonal first in each column */
        size_t base = 0;
        for (int j = 0; j < nv; j++) {
            d[j] = creal(ap[base]);
            if (j < nv - 1) {
                e[j]   = cabs(ap[base + 1]);
                tau[j] = 0.0 + 0.0 * _Complex_I;
            }
            base += (size_t)(nv - j);
        }
    }
}
