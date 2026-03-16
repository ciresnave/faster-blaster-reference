/* cpertb - Perturb diagonal: A[i,i] += pertval for i=0..n-1 */
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void cpertb_(int *n, float _Complex *a, int *lda, float *pertval) {
    int nn = *n, la = *lda;
    float pv = *pertval;
    for (int i = 0; i < nn; i++) {
        a[i + i*la] += pv + 0.0f * _Complex_I;
    }
}

