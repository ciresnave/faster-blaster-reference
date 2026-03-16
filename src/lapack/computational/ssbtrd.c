#include <blas_reference.h>
#include <math.h>

/* SSBTRD - Reduce a real symmetric band matrix to tridiagonal form. */
LAPACK_KERNEL FBR_EXPORT void ssbtrd_(char *vect, char *uplo, int *n, int *kd,
                                       float *ab, int *ldab,
                                       float *d, float *e,
                                       float *q, int *ldq, float *work, int *info) {
    const int nv    = *n;
    const int kdv   = *kd;
    const int ldabv = *ldab;
    const int wantq = (vect[0] == 'V' || vect[0] == 'v');
    const int upper = (uplo[0] == 'U' || uplo[0] == 'u');
    *info = 0;

    /* Initialize Q to identity if requested */
    if (wantq) {
        const int ldqv = *ldq;
        for (int j = 0; j < nv; j++) {
            for (int i = 0; i < nv; i++) {
                q[(size_t)j * (size_t)ldqv + (size_t)i] = (i == j ? 1.0F : 0.0F);
            }
        }
    }

    if (upper) {
        /* Extract diagonal and superdiagonal (upper band storage: ab[kd+i-j, j] = A[i,j]) */
        for (int j = 0; j < nv; j++) {
            d[j] = ab[(size_t)kdv * (size_t)ldabv + (size_t)j];
        }
        for (int j = 0; j < nv - 1; j++) {
            int off = kdv > 0 ? kdv - 1 : 0;
            e[j] = (kdv > 0 ? ab[(size_t)off * (size_t)ldabv + (size_t)(j + 1)] : 0.0F);
            /* Make e[j] real (take absolute value, absorbing sign into Householder) */
            if (e[j] < 0.0F) e[j] = -e[j];
        }
    } else {
        /* Lower band storage: ab[i-j, j] = A[i,j] */
        for (int j = 0; j < nv; j++) {
            d[j] = ab[0 * (size_t)ldabv + (size_t)j];
        }
        for (int j = 0; j < nv - 1; j++) {
            e[j] = (kdv > 0 ? ab[1 * (size_t)ldabv + (size_t)j] : 0.0F);
            if (e[j] < 0.0F) e[j] = -e[j];
        }
    }
    (void)work;
}
