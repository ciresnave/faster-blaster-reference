#include <blas_reference.h>
#include <stdlib.h>

extern void sgttrf_(const int *n, float *dl, float *d, float *du, float *du2, int *ipiv, int *info);
extern void sgttrs_(const char *trans, const int *n, const int *nrhs, float *dl, float *d, float *du, float *du2,
                    const int *ipiv, float *b, const int *ldb, int *info);

/* Solve A * X = B for a real tridiagonal matrix using the existing GTTRF/GTTRS kernels. */
FBR_EXPORT void sgtsv_(int *n, int *nrhs, float *dl, float *d, float *du, float *b, int *ldb, int *info) {
    float *du2 = NULL;
    int *ipiv = NULL;
    char trans = 'N';

    *info = 0;
    if (*n < 0) {
        *info = -1;
        return;
    }
    if (*nrhs < 0) {
        *info = -2;
        return;
    }
    if (*ldb < ((*n > 0) ? *n : 1)) {
        *info = -7;
        return;
    }
    if (*n == 0 || *nrhs == 0) {
        return;
    }

    du2 = (float *)calloc((size_t)((*n > 1) ? (*n - 2 > 0 ? *n - 2 : 0) : 0), sizeof(float));
    ipiv = (int *)malloc((size_t)(*n) * sizeof(int));
    if (!ipiv || ((*n > 2) && !du2)) {
        free(du2);
        free(ipiv);
        *info = -100;
        return;
    }

    sgttrf_(n, dl, d, du, du2, ipiv, info);
    if (*info == 0) {
        sgttrs_(&trans, n, nrhs, dl, d, du, du2, ipiv, b, ldb, info);
    }

    free(du2);
    free(ipiv);
}
