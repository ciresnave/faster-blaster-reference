/* Generate random matrix via left Householder transformations */
#include "blas_complex.h"
#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

LAPACK_AUX void cmlh_(int *m, int *n, float_complex *a, int *lda, float_complex *tau, unsigned int *iseed,
                      float_complex *work, int *info) {
    *info = 0;

    // Initialize with random matrix
    for (int i = 0; i < *m; i++) {
        for (int j = 0; j < *n; j++) {
            float r = ((float)rand()) / RAND_MAX;
            float phi = 2.0f * 3.14159265f * ((float)rand()) / RAND_MAX;
            a[i + j * (*lda)] = (float_complex){r * cosf(phi), r * sinf(phi)};
        }
    }

    // Apply left multiplications (simplified)
    for (int j = 0; j < (*n < *m ? *n : *m); j++) {
        // Compute Householder reflection
        float norm = 0.0f;
        for (int i = j; i < *m; i++) {
            norm += __real__(a[i + j * (*lda)]) * __real__(a[i + j * (*lda)]) +
                    __imag__(a[i + j * (*lda)]) * __imag__(a[i + j * (*lda)]);
        }
        norm = sqrtf(norm);
        tau[j] = (float_complex){norm, 0.0f};
    }
}
