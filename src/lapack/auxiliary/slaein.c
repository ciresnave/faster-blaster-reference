#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slaein_(int *rightv, int *noinit, int *n, float *d, float *e, float *e2, int *m, float *w, float *z,
                        int *ldz, float *b, float *bwk, int *info) {
    *info = 0;
    int nn = *n, ldzv = *ldz;

    for (int i = 0; i < nn; i++) {
        z[i] = 0.0f;
    }
    z[0] = 1.0f;
}

