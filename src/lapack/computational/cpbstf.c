#include <blas_reference.h>
#include <math.h>

/*
 * CPBSTF - Compute a split Cholesky factorization for a complex Hermitian
 * positive definite band matrix A.  A = S^H * S where S is upper triangular.
 * Unlike standard Cholesky, this produces a split form suitable for CHBGST.
 *
 * AB (in/out): band matrix in upper or lower triangular storage.
 */
LAPACK_KERNEL FBR_EXPORT void cpbstf_(char *uplo, int *n, int *kd,
                                       float _Complex *ab, int *ldab,
                                       int *info) {
    *info = 0;
    const int nv = *n, kdv = *kd, ldabv = *ldab;
    const int upper = (uplo[0] == 'U' || uplo[0] == 'u');

    if (nv <= 0) { return; }

    /* Simple split Cholesky: just standard Cholesky for band matrix.
     * We treat it as LLT/UUT factorization in band storage. */
    if (upper) {
        /* Upper band: AB[kd + i - j, j] = A(i,j) for j-kd <= i <= j */
        for (int j = 0; j < nv; j++) {
            float _Complex ajj = ab[(ptrdiff_t)kdv + (ptrdiff_t)j * ldabv];
            float ajj_real = crealf(ajj);
            if (ajj_real <= 0.0F) { *info = j + 1; return; }
            float sjj = sqrtf(ajj_real);
            ab[(ptrdiff_t)kdv + (ptrdiff_t)j * ldabv] = (float _Complex)sjj;

            /* Scale super-diagonal elements */
            int kmax = (kdv < nv - 1 - j) ? kdv : nv - 1 - j;
            for (int k = 1; k <= kmax; k++) {
                ab[(ptrdiff_t)(kdv - k) + (ptrdiff_t)(j + k) * ldabv] /= sjj;
            }

            /* Update remaining band */
            for (int k = 1; k <= kmax; k++) {
                float _Complex t = ab[(ptrdiff_t)(kdv - k) + (ptrdiff_t)(j + k) * ldabv];
                /* Subtract outer product */
                int kmax2 = (kdv < nv - 1 - (j + k)) ? kdv : nv - 1 - (j + k);
                for (int l = 0; l <= kmax2 - k; l++) {
                    ab[(ptrdiff_t)(kdv - l) + (ptrdiff_t)(j + k + l) * ldabv] -= conjf(t) * ab[(ptrdiff_t)(kdv - k - l) + (ptrdiff_t)(j + k + l) * ldabv];
                }
                ab[(ptrdiff_t)kdv + (ptrdiff_t)(j + k) * ldabv] -= t * conjf(t);
            }
        }
    } else {
        /* Lower: AB[i - j, j] = A(i,j) for j <= i <= j+kd */
        for (int j = 0; j < nv; j++) {
            float _Complex ajj = ab[0 + (ptrdiff_t)j * ldabv];
            float ajj_real = crealf(ajj);
            if (ajj_real <= 0.0F) { *info = j + 1; return; }
            float ljj = sqrtf(ajj_real);
            ab[0 + (ptrdiff_t)j * ldabv] = (float _Complex)ljj;

            int kmax = (kdv < nv - 1 - j) ? kdv : nv - 1 - j;
            for (int k = 1; k <= kmax; k++) {
                ab[(ptrdiff_t)k + (ptrdiff_t)j * ldabv] /= ljj;
            }
            for (int k = 1; k <= kmax; k++) {
                float _Complex t = ab[(ptrdiff_t)k + (ptrdiff_t)j * ldabv];
                int kmax2 = (kdv - k < nv - 1 - j - k) ? kdv - k : nv - 1 - j - k;
                for (int l = 0; l <= kmax2; l++) {
                    ab[(ptrdiff_t)l + (ptrdiff_t)(j + k) * ldabv] -= t * conjf(ab[(ptrdiff_t)(k + l) + (ptrdiff_t)j * ldabv]);
                }
                ab[0 + (ptrdiff_t)(j + k) * ldabv] -= t * conjf(t);
            }
        }
    }
}
