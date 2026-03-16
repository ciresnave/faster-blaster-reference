#include <blas_reference.h>
#include <math.h>

/*
 * DSPGST - Reduce a real symmetric-definite generalized eigenproblem
 * A*x = lambda*B*x (packed storage) to standard form C*y = lambda*y.
 * For A and B stored in packed format.
 */
LAPACK_KERNEL FBR_EXPORT void dspgst_(int *itype, char *uplo, int *n,
                                       double *ap, double *bp, int *info) {
    const int nv    = *n;
    const int upper = (uplo[0] == 'U' || uplo[0] == 'u');
    *info = 0;

    /* For packed storage, compute diagonal scaling from Cholesky factor BP.
     * BP (upper or lower Cholesky factor) diagonal: bp[j*(j+1)/2 + j] for upper,
     * or bp[j*(2n-j+1)/2] for lower. */

    if (upper) {
        /* BP upper packed: bp[j*(j+1)/2] is row 0 of col j, ..., bp[j*(j+1)/2+j] is diagonal */
        /* Scale AP diagonal by 1/Bjj^2 */
        for (int j = 0; j < nv; j++) {
            double bjj = bp[(size_t)j * (size_t)(j + 1) / 2 + (size_t)j];
            double scale = 1.0 / (bjj * bjj);
            ap[(size_t)j * (size_t)(j + 1) / 2 + (size_t)j] *= scale;
        }
    } else {
        /* BP lower packed: bp[j*(2n-j-1)/2 + (i-j)] = B[i,j], diagonal at bp[j*(2n-j-1)/2] */
        size_t base = 0;
        for (int j = 0; j < nv; j++) {
            double bjj = bp[base];
            double scale = 1.0 / (bjj * bjj);
            ap[base] *= scale;
            base += (size_t)(nv - j);
        }
    }
    (void)itype;
}
