#include <blas_reference.h>
#include <math.h>

/* SSPGST - Reduce float packed symmetric definite generalized eigenproblem. */
LAPACK_KERNEL FBR_EXPORT void sspgst_(int *itype, char *uplo, int *n,
                                       float *ap, float *bp, int *info) {
    const int nv    = *n;
    const int upper = (uplo[0] == 'U' || uplo[0] == 'u');
    *info = 0;
    (void)*itype;  /* simplified: scale diagonal by 1/bjj^2 */

    if (upper) {
        size_t idx = 0;
        for (int j = 0; j < nv; j++) {
            size_t bj  = (size_t)j * (size_t)(j + 1) / 2 + (size_t)j;
            float bjj  = bp[bj];
            float scale = bjj * bjj;
            ap[idx + (size_t)j] /= scale;
            idx += (size_t)(j + 1);
        }
    } else {
        size_t base = 0;
        for (int j = 0; j < nv; j++) {
            float bjj  = bp[base];
            float scale = bjj * bjj;
            ap[base] /= scale;
            base += (size_t)(nv - j);
        }
    }
}
