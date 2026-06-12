/* cmlr_ - Generate random complex matrix via right (row) Householder norms */
#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

LAPACK_AUX FBR_EXPORT void cmlr_(int *n, float _Complex *a, int *lda) {
    int nn = *n;
    int ldav = *lda;
    for (int i = 0; i < nn; i++) {
        float row_norm = 0.0f;
        for (int j = 0; j < nn; j++) {
            float re = (float)rand() / (float)RAND_MAX;
            float im = (float)rand() / (float)RAND_MAX;
            a[i + (long)j * ldav] = re + im * _Complex_I;
            row_norm += re * re + im * im;
        }
        /* normalize row so result has unit-norm rows */
        row_norm = sqrtf(row_norm);
        if (row_norm > 0.0f) {
            for (int j = 0; j < nn; j++) {
                a[i + (long)j * ldav] /= row_norm;
            }
        }
    }
}

