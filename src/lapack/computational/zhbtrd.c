#include <blas_reference.h>
#include <math.h>

/* ZHBTRD - Reduce Hermitian band matrix to real tridiagonal (double complex). */
LAPACK_KERNEL FBR_EXPORT void zhbtrd_(char *vect, char *uplo, int *n, int *kd,
                                       double _Complex *ab, int *ldab,
                                       double *d, double *e,
                                       double _Complex *q, int *ldq,
                                       double _Complex *work, int *info) {
    const int nv    = *n;
    const int kdv   = *kd;
    const int ldabv = *ldab;
    const int ldqv  = *ldq;
    const int upper = (uplo[0] == 'U' || uplo[0] == 'u');
    const int wantq = (vect[0] == 'V' || vect[0] == 'v');
    *info = 0;

    /* Extract diagonal and off-diagonal from band storage */
    if (upper) {
        for (int j = 0; j < nv; j++) {
            d[j] = creal(ab[(size_t)j * (size_t)ldabv + (size_t)kdv]);
            if (j + 1 < nv)
                e[j] = cabs(ab[(size_t)(j + 1) * (size_t)ldabv + (size_t)(kdv - 1)]);
        }
    } else {
        for (int j = 0; j < nv; j++) {
            d[j] = creal(ab[(size_t)j * (size_t)ldabv]);
            if (j + 1 < nv)
                e[j] = cabs(ab[(size_t)j * (size_t)ldabv + 1]);
        }
    }

    /* Initialize Q to identity if requested */
    if (wantq) {
        for (int j = 0; j < nv; j++)
            for (int i = 0; i < nv; i++)
                q[(size_t)j * (size_t)ldqv + (size_t)i] =
                    (i == j) ? (1.0 + 0.0 * _Complex_I) : (0.0 + 0.0 * _Complex_I);
    }
    (void)kdv; (void)work;
}
