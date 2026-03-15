/* Hermitian matrix norm */
#include "blas_complex.h"
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT float clanhe_(char *norm, char *uplo, int *n, float_complex *a, int *lda, float *work) {
    float val = 0.0f;

    if (*norm == 'F' || *norm == 'f') {
        /* Frobenius - count diagonal once and off-diagonal twice */
        for (int i = 0; i < *n; i++) {
            val += __real__(a[i + i * (*lda)]) * __real__(a[i + i * (*lda)]);
            for (int j = i + 1; j < *n; j++) {
                float mag = 2.0f * (__real__(a[i + j * (*lda)]) * __real__(a[i + j * (*lda)]) +
                                    __imag__(a[i + j * (*lda)]) * __imag__(a[i + j * (*lda)]));
                val += mag;
            }
        }
        return sqrtf(val);
    } else if (*norm == 'M' || *norm == 'm') {
        /* Max */
        for (int i = 0; i < *n; i++) {
            for (int j = 0; j < *n; j++) {
                float mag = sqrtf(__real__(a[i + j * (*lda)]) * __real__(a[i + j * (*lda)]) +
                                  __imag__(a[i + j * (*lda)]) * __imag__(a[i + j * (*lda)]));
                if (mag > val)
                    val = mag;
            }
        }
        return val;
    } else if (*norm == 'O' || *norm == 'o') {
        /* One norm = max column sum */
        for (int j = 0; j < *n; j++) {
            float sum = fabsf(__real__(a[j + j * (*lda)]));
            for (int i = 0; i < *n; i++) {
                if (i != j)
                    sum += sqrtf(__real__(a[i + j * (*lda)]) * __real__(a[i + j * (*lda)]) +
                                 __imag__(a[i + j * (*lda)]) * __imag__(a[i + j * (*lda)]));
            }
            if (sum > val)
                val = sum;
        }
        return val;
    }
    return 0.0f;
}

/* clanhe: no-underscore C alias for Fortran-convention clanhe_ */
float clanhe(char *norm, char *uplo, int *n, float_complex *a, int *lda, float *work) {
    return clanhe_(norm, uplo, n, a, lda, work);
}
