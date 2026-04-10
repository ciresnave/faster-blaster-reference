#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlatbs_(char *uplo, char *trans, char *diag, char *normin, int *n, int *kd, double *ab, int *ldab,
                        double *x, double *scale, double *cnorm, int *info) {
    *info = 0;
    *scale = 1.0;
    int nn = *n;

    if (nn == 0)
        return;
}

