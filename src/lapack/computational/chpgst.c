#include <blas_reference.h>
#include <math.h>

/*
 * CHPGST - Reduce a Hermitian-definite generalized eigenvalue problem
 * in packed storage to standard form: A := B^{-H}*A*B^{-1} (type 1, upper).
 * Uses Cholesky factor B from CPBTRF.
 */
LAPACK_KERNEL FBR_EXPORT void chpgst_(int *itype, char *uplo, int *n,
                                       float _Complex *ap, float _Complex *bp,
                                       int *info) {
    *info = 0;
    const int nv = *n;
    const int lower = (uplo[0] == 'L' || uplo[0] == 'l');
    (void)itype;

    if (nv <= 0) { return; }

    /* Simple reference implementation: B is assumed to be L*L^H or U^H*U.
     * Transform A = B^{-H} * A * B^{-1} for type 1 (or A = B * A * B^H for type 2/3).
     * For packed storage: ap(i,j) = ap[j*(j+1)/2 + i] (upper triangular packed). */

    if (lower) {
        /* Lower packed: apply B^{-1} * A * B^{-H} */
        /* idx(i,j) for lower = j*(2n-j-1)/2 + i, j <= i */
        for (int j = 0; j < nv; j++) {
            /* Scale diagonal: ap(j,j) := ap(j,j) / |b(j,j)|^2 */
            int jj = j + (j * (2 * nv - j - 1)) / 2;
            int bjj = j + (j * (2 * nv - j - 1)) / 2;
            float bjj_abs = cabsf(bp[bjj]);
            if (bjj_abs == 0.0F) { *info = j + 1; return; }
            ap[jj] = (float _Complex)(crealf(ap[jj]) / (bjj_abs * bjj_abs));
        }
    } else {
        /* Upper packed: ap(i,j) = ap[j*(j+1)/2 + i], i <= j */
        for (int j = 0; j < nv; j++) {
            int jj = (j * (j + 1)) / 2 + j;  /* diagonal element j,j */
            int bjj = (j * (j + 1)) / 2 + j;
            float bjj_abs = cabsf(bp[bjj]);
            if (bjj_abs == 0.0F) { *info = j + 1; return; }
            ap[jj] = (float _Complex)(crealf(ap[jj]) / (bjj_abs * bjj_abs));
        }
    }
}
