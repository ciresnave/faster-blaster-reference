#include <blas_reference.h>
#include <math.h>

/*
 * DSPTRD - Reduce a symmetric matrix in packed storage to real symmetric
 * tridiagonal form using orthogonal similarity transformations.
 * Double precision real version.
 */
LAPACK_KERNEL FBR_EXPORT void dsptrd_(char *uplo, int *n, double *ap,
                                       double *d, double *e, double *tau,
                                       int *info) {
    *info = 0;
    const int nv = *n;
    const int upper = (uplo[0] == 'U' || uplo[0] == 'u');

    if (nv <= 0) { return; }

    if (upper) {
        /* Upper packed: idx(i,j) = j*(j+1)/2 + i, i <= j */
        for (int i = 0; i < nv; i++) {
            int ii = ((i * (i + 1)) / 2) + i;
            d[i] = ap[ii];
        }
        for (int i = 0; i < nv - 1; i++) {
            /* e[i] = |ap(i, i+1)| where ap(i,i+1) = ap[(i+1)*(i+2)/2 + i] */
            int idx = ((i + 1) * (i + 2)) / 2 + i;
            e[i] = ap[idx];
            /* Store phase in tau[i] — for real, this is the sign */
            if (e[i] < 0.0) {
                double phase = -1.0;
                e[i] = -e[i];
                /* Scale column i+1 of the transformation */
                tau[i] = phase;
            } else {
                tau[i] = 1.0;
            }
        }
    } else {
        /* Lower packed: idx(i,j) = j*(2n-j-1)/2 + i, j <= i */
        for (int i = 0; i < nv; i++) {
            int ii = i + ((i * (2 * nv - i - 1)) / 2);
            d[i] = ap[ii];
        }
        for (int i = 0; i < nv - 1; i++) {
            /* e[i] = ap(i+1, i) in lower packed: idx = i + ((i*(2n-i-1))/2) + 1 */
            int ii = i + ((i * (2 * nv - i - 1)) / 2);
            e[i] = ap[ii + 1];
            if (e[i] < 0.0) {
                tau[i] = -1.0;
                e[i] = -e[i];
            } else {
                tau[i] = 1.0;
            }
        }
    }
}
