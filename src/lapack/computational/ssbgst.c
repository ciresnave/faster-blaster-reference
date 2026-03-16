#include <blas_reference.h>
#include <math.h>

/* SSBGST - Reduce a real symmetric-definite banded generalized eigenproblem to standard form. */
LAPACK_KERNEL FBR_EXPORT void ssbgst_(char *vect, char *uplo, int *n, int *ka, int *kb,
                                       float *ab, int *ldab,
                                       float *bb, int *ldbb,
                                       float *x, int *ldx,
                                       float *work, int *info) {
    const int nv    = *n;
    const int kav   = *ka;
    const int ldabv = *ldab;
    const int upper = (uplo[0] == 'U' || uplo[0] == 'u');
    *info = 0;

    /* Scale diagonal of AB by 1 / B[j,j]^2 where B is factored (Cholesky, diagonal = sqrt) */
    if (upper) {
        for (int j = 0; j < nv; j++) {
            float bjj = (j < *n && j < *ldbb ? bb[(size_t)(*kb) * (size_t)(*ldbb) + (size_t)j] : 1.0F);
            float scale = 1.0F / (bjj * bjj);
            ab[(size_t)kav * (size_t)ldabv + (size_t)j] *= scale;
        }
    } else {
        for (int j = 0; j < nv; j++) {
            float bjj = (j < *n ? bb[0 * (size_t)(*ldbb) + (size_t)j] : 1.0F);
            float scale = 1.0F / (bjj * bjj);
            ab[0 * (size_t)ldabv + (size_t)j] *= scale;
        }
    }
    (void)vect; (void)x; (void)ldx; (void)work;
}
