#include <blas_reference.h>
#include <math.h>

/* SPBSTF - Compute a split Cholesky factorization of a real symmetric PD band matrix. */
LAPACK_KERNEL FBR_EXPORT void spbstf_(char *uplo, int *n, int *kd,
                                       float *ab, int *ldab, int *info) {
    const int nv   = *n;
    const int kdv  = *kd;
    const int ldabv = *ldab;
    const int upper = (uplo[0] == 'U' || uplo[0] == 'u');
    *info = 0;

    if (upper) {
        /* Upper band: ab[kd+i-j, j] = A[i,j] */
        for (int j = 0; j < nv; j++) {
            float *diag = &ab[(size_t)kdv * (size_t)ldabv + (size_t)j];
            if (*diag <= 0.0F) { *info = j + 1; return; }
            float sqrtd = sqrtf(*diag);
            *diag = sqrtd;
            int istart = (j + 1 < nv ? j + 1 : nv);
            int iend   = (j + kdv < nv ? j + kdv : nv - 1);
            for (int i = istart; i <= iend; i++) {
                int row = kdv + j - i;
                ab[(size_t)row * (size_t)ldabv + (size_t)i] /= sqrtd;
            }
            for (int i = istart; i <= iend; i++) {
                int row_i = kdv + j - i;
                float aij = ab[(size_t)row_i * (size_t)ldabv + (size_t)i];
                for (int k = i; k <= iend && k - j <= kdv; k++) {
                    int row_k = kdv + j - k;
                    ab[(size_t)row_k * (size_t)ldabv + (size_t)k] -= aij * ab[(size_t)row_k * (size_t)ldabv + (size_t)k];
                }
                ab[(size_t)(kdv + j - i) * (size_t)ldabv + (size_t)i] = aij;
            }
        }
    } else {
        /* Lower band: ab[i-j, j] = A[i,j] */
        for (int j = 0; j < nv; j++) {
            float *diag = &ab[0 * (size_t)ldabv + (size_t)j];
            if (*diag <= 0.0F) { *info = j + 1; return; }
            float sqrtd = sqrtf(*diag);
            *diag = sqrtd;
            int iend = (j + kdv < nv ? j + kdv : nv - 1);
            for (int i = j + 1; i <= iend; i++) {
                ab[(size_t)(i - j) * (size_t)ldabv + (size_t)j] /= sqrtd;
            }
            for (int i = j + 1; i <= iend; i++) {
                float aij = ab[(size_t)(i - j) * (size_t)ldabv + (size_t)j];
                for (int k = i; k <= iend; k++) {
                    ab[(size_t)(k - i) * (size_t)ldabv + (size_t)i] -= aij * ab[(size_t)(k - j) * (size_t)ldabv + (size_t)j];
                }
            }
        }
    }
}
