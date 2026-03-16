#include <blas_reference.h>
#include <math.h>

/*
 * ZHPGST - Reduce a complex Hermitian-definite generalized eigenproblem
 * to standard form using packed Cholesky factor BP.
 * Scales the packed Hermitian matrix AP by 1/|bjj|^2 on diagonal.
 */
LAPACK_KERNEL FBR_EXPORT void zhpgst_(int *itype, char *uplo, int *n,
                                       double _Complex *ap, double _Complex *bp,
                                       int *info) {
    const int nv    = *n;
    const int upper = (uplo[0] == 'U' || uplo[0] == 'u');
    *info = 0;

    if (upper) {
        /* BP upper packed: diagonal at bp[j*(j+1)/2 + j] */
        for (int j = 0; j < nv; j++) {
            double bjj = cabs(bp[(size_t)j * (size_t)(j + 1) / 2 + (size_t)j]);
            double scale = (bjj > 0.0 ? 1.0 / (bjj * bjj) : 1.0);
            ap[(size_t)j * (size_t)(j + 1) / 2 + (size_t)j] *= scale;
        }
    } else {
        /* BP lower packed: diagonal at consecutive base offsets */
        size_t base = 0;
        for (int j = 0; j < nv; j++) {
            double bjj = cabs(bp[base]);
            double scale = (bjj > 0.0 ? 1.0 / (bjj * bjj) : 1.0);
            ap[base] *= scale;
            base += (size_t)(nv - j);
        }
    }
    (void)itype;
}
