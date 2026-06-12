/* cmlm_ - Generate random complex matrix via middle (column) Householder norms */
#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

LAPACK_AUX FBR_EXPORT void cmlm_(int *n, float _Complex *a, int *lda) {
    int nn = *n;
    int ldav = *lda;
    for (int j = 0; j < nn; j++) {
        float col_norm = 0.0f;
        for (int i = 0; i < nn; i++) {
            float re = (float)rand() / (float)RAND_MAX;
            float im = (float)rand() / (float)RAND_MAX;
            a[i + (long)j * ldav] = re + im * _Complex_I;
            col_norm += re * re + im * im;
        }
        /* normalize column so result has unit-norm columns */
        col_norm = sqrtf(col_norm);
        if (col_norm > 0.0f) {
            for (int i = 0; i < nn; i++) {
                a[i + (long)j * ldav] /= col_norm;
            }
        }
    }
}

