#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slatbs_(char *uplo, char *trans, char *diag, char *normin, int *n, int *kd, float *ab, int *ldab,
                        float *x, float *scale, float *cnorm, int *info) {
    *info = 0;
    *scale = 1.0f;
    int nn = *n;

    if (nn == 0)
        return;
}

